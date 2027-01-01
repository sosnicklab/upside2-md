#ifndef CG_PAIR_INTERACTION_H
#define CG_PAIR_INTERACTION_H

#include "vector_math.h"
#include "spline.h"
#include "edge_params.h"

//! The CG-DM side-chain pair forms, as `py/cg_pair_forms.py` defines them and `parameters/cg_dm/
//! sidechain_pair.h5` stores them.  The energy the engine evaluates is `stored_table_energy`:
//!
//!     E(r, O) = B(r).c_iso + sum_k (B(r).c_k_rad) [ env(r) A_k(O) + (1 - env(r)) m_k ]
//!
//! with B the cardinal cubic basis clamped to [1, count-2], A_k a product of angular tables, m_k that
//! product's mean over its own reference measure, and env the inner envelope below the first knot.
//! Neither the fit's `tanh` nor its `product_mean` subtraction appears here: both are folded into the
//! stored coefficients at write time, so reapplying either would make the engine disagree with the file
//! it reads (`upside4/findings.md` 4.20).

namespace cg_pair {

constexpr static const int n_knot_azimuth = 12;   // AZIMUTH_COEFFICIENTS
constexpr static const int n_knot_cosine  = 15;   // COSINE_COEFFICIENTS
constexpr static const float two_pi = 6.2831853071795864769f;
constexpr static const float knot_spacing_ang = 0.7f;   // KNOT_SPACING_ANG

//! The cosine spline coordinate of `angular_coord` in `src/bead_interaction.h` and of `CosineSpline.design`:
//! [-1, 1] covers the spline's whole domain [1, n_knot_cosine-2], so every coefficient is free.
constexpr static const float inv_dtheta = (n_knot_cosine-3)/2.f;

//! `sum_j cosine_mean_weight(j) c_j` is a cosine table's mean over a uniform cosine, the gauge
//! `product_mean` fixes.
//!
//! These are `CosineSpline.mean_weight` in `py/cg_pair_forms.py`, the design matrix at 4001 points on
//! [-1, 1] averaged down a column.  The exact integral of the basis would be (1, 12, 23, 24 ... 24, 23,
//! 12, 1)/288 and differs from this in the fourth decimal; the discrete average is what
//! `fitted_coefficients` folded into the stored isotropic table, so it is the only vector that makes the
//! engine agree with the file.  `tests/test_cg_pair_tables.py` holds the two to float32.
//!
//! A function over a local array rather than a constant array: device code may read a namespace-scope
//! constant of a builtin scalar type by value but not one of array type (CUDA C++ Programming Guide,
//! const-qualified variables), and the mean is part of the energy, so both engines evaluate it.
UPSIDE_HD inline float cosine_mean_weight(int j) {
    const float weight[n_knot_cosine] = {
        3.492213752e-03f, 4.173956511e-02f, 7.986194771e-02f, 8.331250521e-02f, 8.331250521e-02f,
        8.331250521e-02f, 8.331250521e-02f, 8.331250521e-02f, 8.331250521e-02f, 8.331250521e-02f,
        8.331250521e-02f, 8.331250521e-02f, 7.986194771e-02f, 4.173956511e-02f, 3.492213752e-03f};
    return weight[j];
}

UPSIDE_HD inline float cosine_mean(const float* coeff) {
    float total = 0.f;
    for(int j=0; j<n_knot_cosine; ++j) total += cosine_mean_weight(j)*coeff[j];
    return total;
}

//! The cosine spline coordinate, held to the domain the cosine of two unit vectors lives in
UPSIDE_HD inline float cosine_coord(float cosine) {
    float c = cosine < -1.f ? -1.f : cosine;
    c = 1.f < c ? 1.f : c;
    return (c + 1.f)*inv_dtheta + 1.f;
}

//! d(cosine_coord)/d(cosine): a cosine the coordinate holds at +/-1 does not enter the energy
UPSIDE_HD inline float cosine_coord_deriv(float cosine) {
    return (cosine < -1.f || 1.f < cosine) ? 0.f : inv_dtheta;
}

//! \brief The damped azimuth factor and its gradient in the line's bead-frame components
//!
//! An azimuth is the angle of the line about a bead's own direction, so where the line *is* that
//! direction the angle does not exist: `arctan2` there is the ratio of two vanishing components and its
//! Cartesian gradient grows as 1/sin(theta).  What has to vanish at the pole is the table's variation,
//! not the factor, so the factor is damped toward the table's own mean (`upside4/findings.md` 4.17):
//!
//!     f(x,y) = P_bar + (x^2 + y^2) (P(atan2(y,x)) - P_bar),   x = u.e1,  y = u.e2
//!
//! with (d, e1, e2) orthonormal and u a unit vector, so x^2 + y^2 = sin^2(theta) exactly.  Written in
//! these components the 1/(x^2+y^2) of d(phi)/d(x,y) cancels against the damping *analytically*, before
//! it is ever formed:
//!
//!     df/dx = 2x (P - P_bar) - y P'(phi)
//!     df/dy = 2y (P - P_bar) + x P'(phi)
//!
//! At x = y = 0 IEEE atan2f(0,0) is 0, so P and P' are finite and both derivatives are exactly 0.f.
//! There is no division to protect and so nothing here is a guard: the expression is the derivative of
//! the energy everywhere, including on the axis, which is what lets a finite-difference test perturb the
//! frame off the manifold and still agree.
//!
//! `phi` is passed in because it is a property of the pose, not of the table: the eight products of one
//! F4b pair read the same two azimuths and would otherwise call `atan2f` sixteen times for one edge.
struct AzimuthFactor {
    float value;   //!< f
    float d_x;     //!< df/dx
    float d_y;     //!< df/dy
    float mean;    //!< P_bar, which the product's own mean also needs
};

UPSIDE_HD inline AzimuthFactor damped_azimuth(
        const float* coeff,   //!< the periodic table, n_knot_azimuth coefficients
        float x,              //!< u . e1
        float y,              //!< u . e2, with e2 = d x e1
        float phi)            //!< atan2f(y, x)
{
    const float scale = n_knot_azimuth/two_pi;
    Vec<2> table = periodic_deBoor_value_and_deriv(coeff, n_knot_azimuth, (phi + 0.5f*two_pi)*scale);
    float p  = table.x();
    float dp = table.y()*scale;          // d/dphi, the table's own derivative in the angle

    AzimuthFactor out;
    out.mean  = periodic_spline_mean(coeff, n_knot_azimuth);
    float gap = p - out.mean;
    out.value = out.mean + (x*x + y*y)*gap;
    out.d_x   = 2.f*x*gap - y*dp;
    out.d_y   = 2.f*y*gap + x*dp;
    return out;
}

//! \brief The inner envelope, `x^2 (3 - 2x)` below the first knot and 1 at or beyond it
//!
//! The radial spline is clamped flat below its first knot and the left end condition fixes the slope
//! rather than the value, so a product's angular factor would survive at a vanishing separation and its
//! tangential force, which carries a 1/r from the unit vector's derivative, would diverge: 69,212 E_up/A
//! at 0.1 A on HIS5-ILE0 before this (`upside4/findings.md` 4.20, and 3.17 before it).
//!
//! `dist_coord` is r in units of the knot spacing, the same coordinate the radial spline is clamped on.
//! The returned derivative is with respect to `dist_coord`.
UPSIDE_HD inline Vec<2> core_envelope(float dist_coord) {
    // `>=` rather than `!(<)`: a NaN separation must flow into the arithmetic and out of the energy, not
    // be turned into a clean 1.f that hides where it came from.
    if(dist_coord >= 1.f) return make_vec2(1.f, 0.f);
    return make_vec2(dist_coord*dist_coord*(3.f - 2.f*dist_coord),
                     6.f*dist_coord*(1.f - dist_coord));
}


//! The short-range side-chain pair block, one per *ordered* pair of bead types (a bead type is a residue
//! type's rotamer state, `bead_order` in the force-field file).  The layout is the file's own
//! (`stored_table_energy`), behind one slot that says which form the pair carries:
//!
//!     [0]                                   n_product: 1 for an F0b pair, 8 for an F4b one
//!     [1, 1+n_knot_radial)                  the isotropic radial table
//!     then n_product_max products of        radial, polar_a, polar_b, twist, azimuth_a, azimuth_b
//!
//! An F0b pair has no twist and no azimuth, so its product carries only the first three blocks and the
//! rest of its 8-product slot is zero and never read: the kernel takes the product count and the form
//! from slot 0, which is what keeps an F0b edge from paying for seven products and three tables it does
//! not have.  The slot is a count rather than a coefficient, so no derivative is taken with respect to
//! it and a perturbation smaller than half a product changes nothing.
constexpr static const int n_knot_radial_short = 12;    // (12-2) x 0.7 A = the 7 A short-range cutoff
constexpr static const int n_product_short     = 8;     // FORM_PRODUCTS["F4b"]
constexpr static const int product_width_short = n_knot_radial_short + 3*n_knot_cosine + 2*n_knot_azimuth;
constexpr static const int n_param_short       = 1 + n_knot_radial_short
                                               + n_product_short*product_width_short;
// offsets inside one block, then inside one product
constexpr static const int off_form      = 0;
constexpr static const int off_isotropic = 1;
constexpr static const int off_product   = off_isotropic + n_knot_radial_short;
constexpr static const int off_radial    = 0;
constexpr static const int off_polar_a   = off_radial   + n_knot_radial_short;
constexpr static const int off_polar_b   = off_polar_a  + n_knot_cosine;
constexpr static const int off_twist     = off_polar_b  + n_knot_cosine;
constexpr static const int off_azimuth_a = off_twist    + n_knot_cosine;
constexpr static const int off_azimuth_b = off_azimuth_a + n_knot_azimuth;

//! \brief One short-range edge: its energy, its sensitivity to both 9-dimensional beads, and (WITH_PARAM_DERIV)
//! its derivative with respect to every coefficient of the pair's block
//!
//! The pose is the six coordinates of `pose_coordinates` in `py/cg_pair_dm.py`, read off the two beads'
//! frames: with u the unit vector from bead 1 to bead 2, `cos_polar_a = u.d1`, `cos_polar_b = -u.d2`,
//! `cos_twist = d1.d2`, and each azimuth the angle of its own bead's line about its direction, measured
//! from its normal.  A bead's frame is (position, direction, normal) and the third axis is d x n, so the
//! azimuth's two components are `x = u.n` and `y = u.(d x n)` for bead 1 and the same of `-u` for bead 2.
//!
//! One scalar kernel serves the host's four lanes and the device's one edge.  The azimuth table is
//! periodic, so the four coefficients a point reads wrap and cannot be loaded as four consecutive floats
//! the way the engine's other splines are; with sixteen of a full edge's forty-nine spline evaluations
//! scalar whatever else is done, and with the product count differing from edge to edge, one kernel that
//! both engines run bit for bit is worth more than the vector width left on the table.
template <bool WITH_PARAM_DERIV>
UPSIDE_HD inline float short_pair_edge(Vec<9> &d1, Vec<9> &d2, float* d_param, const float* p,
        const Vec<9> &x1, const Vec<9> &x2)
{
    const int   n_product = int(p[off_form] + 0.5f);
    const bool  full      = n_product > 1;   // F4b reads the twist and the two azimuths; F0b has neither
    const float inv_dx    = 1.f/knot_spacing_ang;

    Vec<3> dir1 = extract<3,6>(x1), nrm1 = extract<6,9>(x1);
    Vec<3> dir2 = extract<3,6>(x2), nrm2 = extract<6,9>(x2);

    Vec<3> displace   = extract<0,3>(x2) - extract<0,3>(x1);
    float  dist2      = mag2(displace);
    float  inv_dist   = rsqrt(dist2);
    float  dist_coord = dist2*inv_dist*inv_dx;
    Vec<3> u          = inv_dist*displace;

    float cos_a = dot(u, dir1), cos_b = -dot(u, dir2), cos_t = dot(dir1, dir2);
    float coord_a = cosine_coord(cos_a), coord_b = cosine_coord(cos_b), coord_t = cosine_coord(cos_t);

    // An F0b pair has no azimuth table, so it pays for neither the third frame axis nor the arctangent.
    // They stay zero rather than being left undefined, which keeps the sensitivities below one expression
    // for both forms: every term they enter is multiplied by a derivative that is zero for F0b.
    Vec<3> side1 = make_zero<3>(), side2 = make_zero<3>();
    float azim_x1 = 0.f, azim_y1 = 0.f, azim_x2 = 0.f, azim_y2 = 0.f;
    float phi1 = 0.f, phi2 = 0.f;
    if(full) {
        side1 = cross(dir1, nrm1);
        side2 = cross(dir2, nrm2);
        azim_x1 =  dot(u, nrm1); azim_y1 =  dot(u, side1);
        azim_x2 = -dot(u, nrm2); azim_y2 = -dot(u, side2);
        phi1 = atan2f(azim_y1, azim_x1); phi2 = atan2f(azim_y2, azim_x2);
    }

    // Inside the first knot the radial tables are flat, so the energy there is the isotropic table alone
    // and every product's mean is what the envelope hands back.  Outside it `1 - env` is exactly zero and
    // the means never enter, which is why they are formed here rather than carried in the parameters.
    const bool in_core = dist_coord < 1.f;
    Vec<2> envelope = core_envelope(dist_coord);
    float  env = envelope.x();

    Vec<2> isotropic = clamped_deBoor_lane(p+off_isotropic, dist_coord, n_knot_radial_short);
    float  energy    = isotropic.x();
    float  d_coord   = isotropic.y();   // d/d(dist_coord), everything radial accumulates here
    float  d_cos_a = 0.f, d_cos_b = 0.f, d_cos_t = 0.f;
    float  d_azim_x1 = 0.f, d_azim_y1 = 0.f, d_azim_x2 = 0.f, d_azim_y2 = 0.f;

#ifndef __CUDACC__  // parameter derivatives are the CPU's (upside3.md 10.2)
    if(WITH_PARAM_DERIV) {
        for(int i=0; i<n_param_short; ++i) d_param[i] = 0.f;
        int bin; float weight[4];
        clamped_deBoor_coeff_deriv(&bin, weight, dist_coord, n_knot_radial_short);
        for(int i=0; i<4; ++i) d_param[off_isotropic+bin+i] += weight[i];
    }
#endif

    for(int k=0; k<n_product; ++k) {
        const float* q = p + off_product + k*product_width_short;

        Vec<2> radial  = clamped_deBoor_lane(q+off_radial, dist_coord, n_knot_radial_short);
        Vec<2> polar_a = bounded_deBoor_lane(q+off_polar_a, coord_a, n_knot_cosine);
        Vec<2> polar_b = bounded_deBoor_lane(q+off_polar_b, coord_b, n_knot_cosine);
        Vec<2> twist   = full ? bounded_deBoor_lane(q+off_twist, coord_t, n_knot_cosine)
                              : make_vec2(1.f, 0.f);

        AzimuthFactor azim_a, azim_b;
        if(full) {
            azim_a = damped_azimuth(q+off_azimuth_a, azim_x1, azim_y1, phi1);
            azim_b = damped_azimuth(q+off_azimuth_b, azim_x2, azim_y2, phi2);
        } else {
            azim_a.value = 1.f; azim_a.d_x = 0.f; azim_a.d_y = 0.f; azim_a.mean = 1.f;
            azim_b = azim_a;
        }

        float angular = polar_a.x()*polar_b.x()*twist.x()*azim_a.value*azim_b.value;

        float mean_a = 0.f, mean_b = 0.f, mean_t = 1.f, mean = 0.f;
        if(in_core) {
            mean_a = cosine_mean(q+off_polar_a);
            mean_b = cosine_mean(q+off_polar_b);
            if(full) mean_t = cosine_mean(q+off_twist);
            mean = mean_a*mean_b*mean_t*azim_a.mean*azim_b.mean;
        }

        float core  = env*angular + (1.f-env)*mean;
        energy     += radial.x()*core;
        d_coord    += radial.y()*core + radial.x()*envelope.y()*(angular - mean);

        float scale = radial.x()*env;
        d_cos_a    += scale*polar_a.y()*cosine_coord_deriv(cos_a)
                      * (polar_b.x()*twist.x()*azim_a.value*azim_b.value);
        d_cos_b    += scale*polar_b.y()*cosine_coord_deriv(cos_b)
                      * (polar_a.x()*twist.x()*azim_a.value*azim_b.value);
        d_cos_t    += scale*twist.y()*cosine_coord_deriv(cos_t)
                      * (polar_a.x()*polar_b.x()*azim_a.value*azim_b.value);

        float through_a = scale*polar_a.x()*polar_b.x()*twist.x()*azim_b.value;
        float through_b = scale*polar_a.x()*polar_b.x()*twist.x()*azim_a.value;
        d_azim_x1 += through_a*azim_a.d_x;  d_azim_y1 += through_a*azim_a.d_y;
        d_azim_x2 += through_b*azim_b.d_x;  d_azim_y2 += through_b*azim_b.d_y;

#ifndef __CUDACC__
        if(WITH_PARAM_DERIV) {
            float* dq = d_param + off_product + k*product_width_short;
            int bin; float weight[4];

            clamped_deBoor_coeff_deriv(&bin, weight, dist_coord, n_knot_radial_short);
            for(int i=0; i<4; ++i) dq[off_radial+bin+i] += weight[i]*core;

            // Each angular table enters the energy twice: through its product's angular factor, which the
            // envelope scales, and through that product's mean, which carries what the envelope takes
            // away.  The second is zero at and beyond the first knot and so costs nothing in a run.
            float gauge = radial.x()*(1.f-env);
            bounded_deBoor_coeff_deriv(&bin, weight, coord_a, n_knot_cosine);
            float rest = scale*polar_b.x()*twist.x()*azim_a.value*azim_b.value;
            for(int i=0; i<4; ++i) dq[off_polar_a+bin+i] += rest*weight[i];
            bounded_deBoor_coeff_deriv(&bin, weight, coord_b, n_knot_cosine);
            rest = scale*polar_a.x()*twist.x()*azim_a.value*azim_b.value;
            for(int i=0; i<4; ++i) dq[off_polar_b+bin+i] += rest*weight[i];
            if(in_core) {
                float rest_mean = gauge*mean_b*mean_t*azim_a.mean*azim_b.mean;
                for(int i=0; i<n_knot_cosine; ++i) dq[off_polar_a+i] += rest_mean*cosine_mean_weight(i);
                rest_mean = gauge*mean_a*mean_t*azim_a.mean*azim_b.mean;
                for(int i=0; i<n_knot_cosine; ++i) dq[off_polar_b+i] += rest_mean*cosine_mean_weight(i);
            }

            if(full) {
                bounded_deBoor_coeff_deriv(&bin, weight, coord_t, n_knot_cosine);
                rest = scale*polar_a.x()*polar_b.x()*azim_a.value*azim_b.value;
                for(int i=0; i<4; ++i) dq[off_twist+bin+i] += rest*weight[i];
                if(in_core) {
                    float rest_mean = gauge*mean_a*mean_b*azim_a.mean*azim_b.mean;
                    for(int i=0; i<n_knot_cosine; ++i) dq[off_twist+i] += rest_mean*cosine_mean_weight(i);
                }

                // d(f)/d(c_j) = (1 - sin^2) / n_knot + sin^2 B_j(phi): the damping toward the table's own
                // mean moves every coefficient, the table's value only the four the point reads.  The
                // squared sine of the line against each bead's axis is formed here, since only the
                // parameter derivative needs it by itself; the energy's own damping takes the two
                // components (`damped_azimuth`).
                const float scale_az = n_knot_azimuth/two_pi;
                const float flat = 1.f/n_knot_azimuth;
                const float sin2_1 = azim_x1*azim_x1 + azim_y1*azim_y1;
                const float sin2_2 = azim_x2*azim_x2 + azim_y2*azim_y2;
                int index[4]; float basis[4], slope[4];

                periodic_deBoor_basis(index, basis, slope, n_knot_azimuth, (phi1 + 0.5f*two_pi)*scale_az);
                for(int i=0; i<n_knot_azimuth; ++i)
                    dq[off_azimuth_a+i] += through_a*(1.f - sin2_1)*flat;
                for(int i=0; i<4; ++i) dq[off_azimuth_a+index[i]] += through_a*sin2_1*basis[i];
                if(in_core) {
                    float rest_mean = gauge*mean_a*mean_b*mean_t*azim_b.mean*flat;
                    for(int i=0; i<n_knot_azimuth; ++i) dq[off_azimuth_a+i] += rest_mean;
                }

                periodic_deBoor_basis(index, basis, slope, n_knot_azimuth, (phi2 + 0.5f*two_pi)*scale_az);
                for(int i=0; i<n_knot_azimuth; ++i)
                    dq[off_azimuth_b+i] += through_b*(1.f - sin2_2)*flat;
                for(int i=0; i<4; ++i) dq[off_azimuth_b+index[i]] += through_b*sin2_2*basis[i];
                if(in_core) {
                    float rest_mean = gauge*mean_a*mean_b*mean_t*azim_a.mean*flat;
                    for(int i=0; i<n_knot_azimuth; ++i) dq[off_azimuth_b+i] += rest_mean;
                }
            }
        }
#endif
    }

    // The pose coordinates that read the line all go back through u, whose Cartesian derivative is the
    // projection off u divided by the separation; the two frames' own axes take the rest.
    Vec<3> sens_u = d_cos_a*dir1 - d_cos_b*dir2
                  + d_azim_x1*nrm1 + d_azim_y1*side1 - d_azim_x2*nrm2 - d_azim_y2*side2;
    Vec<3> d_displace = (d_coord*inv_dx)*u + inv_dist*(sens_u - dot(sens_u,u)*u);

    store<0,3>(d1, -d_displace);
    store<3,6>(d1, d_cos_a*u + d_cos_t*dir2 + d_azim_y1*cross(nrm1,u));
    store<6,9>(d1, d_azim_x1*u + d_azim_y1*cross(u,dir1));

    store<0,3>(d2, d_displace);
    store<3,6>(d2, -d_cos_b*u + d_cos_t*dir1 - d_azim_y2*cross(nrm2,u));
    store<6,9>(d2, -d_azim_x2*u - d_azim_y2*cross(u,dir2));

    return energy;
}

//! The two angular blocks of one product read the two beads in order, so exchanging the beads exchanges
//! them.  Radial and twist are symmetric in the two beads and stay put.
UPSIDE_HD inline int exchanged_within_product(int within) {
    if(off_polar_a   <= within && within < off_polar_b)   return within + n_knot_cosine;
    if(off_polar_b   <= within && within < off_twist)     return within - n_knot_cosine;
    if(off_azimuth_a <= within && within < off_azimuth_b) return within + n_knot_azimuth;
    if(off_azimuth_b <= within)                           return within - n_knot_azimuth;
    return within;
}


//! The long-range residue pair block, one per *ordered* pair of residue types (`residue_order` in the
//! force-field file), read on the bead a residue's rotamer states merge to at their Dunbrack priors.  It
//! is the file's F0b row with no form slot in front of it, since the long range carries one form:
//!
//!     [0, n_knot_radial_long)   the isotropic radial table
//!     then one product of       radial, polar_a, polar_b
//!
//! The radial count is 27 against the short table's 12, which is the 17.5 A cutoff at the same knot
//! spacing.  The form has no twist and no azimuth, so a bead here is (position, direction) and carries no
//! normal, and the exchange of the two beads is the exchange of the two polar tables alone.
constexpr static const int n_knot_radial_long = 27;    // (27-2) x 0.7 A = the 17.5 A long-range cutoff
constexpr static const int n_param_long       = 2*n_knot_radial_long + 2*n_knot_cosine;
constexpr static const int off_long_isotropic = 0;
constexpr static const int off_long_radial    = n_knot_radial_long;
constexpr static const int off_long_polar_a   = off_long_radial  + n_knot_radial_long;
constexpr static const int off_long_polar_b   = off_long_polar_a + n_knot_cosine;

//! \brief One long-range edge, the F0b counterpart of `short_pair_edge` on 6-dimensional beads
//!
//! Written out rather than shared with the short kernel: the two forms differ in their radial count, in
//! whether a product loop exists at all, and in whether a bead carries a normal, and what they have in
//! common is already factored above as the coordinate, the mean and the envelope.
template <bool WITH_PARAM_DERIV>
UPSIDE_HD inline float long_pair_edge(Vec<6> &d1, Vec<6> &d2, float* d_param, const float* p,
        const Vec<6> &x1, const Vec<6> &x2)
{
    const float inv_dx = 1.f/knot_spacing_ang;

    Vec<3> dir1 = extract<3,6>(x1), dir2 = extract<3,6>(x2);
    Vec<3> displace   = extract<0,3>(x2) - extract<0,3>(x1);
    float  dist2      = mag2(displace);
    float  inv_dist   = rsqrt(dist2);
    float  dist_coord = dist2*inv_dist*inv_dx;
    Vec<3> u          = inv_dist*displace;

    float cos_a = dot(u, dir1), cos_b = -dot(u, dir2);
    float coord_a = cosine_coord(cos_a), coord_b = cosine_coord(cos_b);

    const bool in_core = dist_coord < 1.f;
    Vec<2> envelope = core_envelope(dist_coord);
    float  env      = envelope.x();

    Vec<2> isotropic = clamped_deBoor_lane(p+off_long_isotropic, dist_coord, n_knot_radial_long);
    Vec<2> radial    = clamped_deBoor_lane(p+off_long_radial,    dist_coord, n_knot_radial_long);
    Vec<2> polar_a   = bounded_deBoor_lane(p+off_long_polar_a, coord_a, n_knot_cosine);
    Vec<2> polar_b   = bounded_deBoor_lane(p+off_long_polar_b, coord_b, n_knot_cosine);

    float angular = polar_a.x()*polar_b.x();
    float mean_a = 0.f, mean_b = 0.f, mean = 0.f;
    if(in_core) {
        mean_a = cosine_mean(p+off_long_polar_a);
        mean_b = cosine_mean(p+off_long_polar_b);
        mean   = mean_a*mean_b;
    }

    float core    = env*angular + (1.f-env)*mean;
    float energy  = isotropic.x() + radial.x()*core;
    float d_coord = isotropic.y() + radial.y()*core + radial.x()*envelope.y()*(angular - mean);
    float scale   = radial.x()*env;
    float d_cos_a = scale*polar_a.y()*cosine_coord_deriv(cos_a)*polar_b.x();
    float d_cos_b = scale*polar_b.y()*cosine_coord_deriv(cos_b)*polar_a.x();

#ifndef __CUDACC__  // parameter derivatives are the CPU's (upside3.md 10.2)
    if(WITH_PARAM_DERIV) {
        for(int i=0; i<n_param_long; ++i) d_param[i] = 0.f;
        int bin; float weight[4];

        clamped_deBoor_coeff_deriv(&bin, weight, dist_coord, n_knot_radial_long);
        for(int i=0; i<4; ++i) d_param[off_long_isotropic+bin+i] += weight[i];
        for(int i=0; i<4; ++i) d_param[off_long_radial   +bin+i] += weight[i]*core;

        // each polar table enters through the angular factor, which the envelope scales, and through the
        // product's mean, which carries what the envelope takes away
        float gauge = radial.x()*(1.f-env);
        bounded_deBoor_coeff_deriv(&bin, weight, coord_a, n_knot_cosine);
        for(int i=0; i<4; ++i) d_param[off_long_polar_a+bin+i] += scale*polar_b.x()*weight[i];
        bounded_deBoor_coeff_deriv(&bin, weight, coord_b, n_knot_cosine);
        for(int i=0; i<4; ++i) d_param[off_long_polar_b+bin+i] += scale*polar_a.x()*weight[i];
        if(in_core) {
            for(int i=0; i<n_knot_cosine; ++i) d_param[off_long_polar_a+i] += gauge*mean_b*cosine_mean_weight(i);
            for(int i=0; i<n_knot_cosine; ++i) d_param[off_long_polar_b+i] += gauge*mean_a*cosine_mean_weight(i);
        }
    }
#endif

    Vec<3> sens_u     = d_cos_a*dir1 - d_cos_b*dir2;
    Vec<3> d_displace = (d_coord*inv_dx)*u + inv_dist*(sens_u - dot(sens_u,u)*u);

    store<0,3>(d1, -d_displace);
    store<3,6>(d1,  d_cos_a*u);
    store<0,3>(d2,  d_displace);
    store<3,6>(d2, -d_cos_b*u);

    return energy;
}


constexpr static const int n_knot_radial_bb   = 24;   // (24-2) x 0.7 A = 15.4 A exact BB-SC cutoff
constexpr static const int n_product_bb       = 4;    // K = 4 damped-azimuth bounded products
constexpr static const int product_width_bb   = n_knot_radial_bb + n_knot_cosine + n_knot_azimuth;  // 51
constexpr static const int n_param_bb_single  = n_knot_radial_bb + n_product_bb*product_width_bb;   // 228
constexpr static const int n_param_bb_triplet = 3*n_param_bb_single;                                // 684
constexpr static const int off_bb_radial      = 0;
constexpr static const int off_bb_polar       = n_knot_radial_bb;
constexpr static const int off_bb_azimuth     = off_bb_polar + n_knot_cosine;

//! \brief Evaluate one of the three BB-type tables (h = 0, 0.5, 1) at a shared BB-SC pose
template <bool WITH_PARAM_DERIV>
UPSIDE_HD inline float bb_sc_single_eval(
        float &d_coord_out, float &d_cos_out, float &d_azim_x_out, float &d_azim_y_out,
        float* d_param, float param_weight, const float* pt,
        float dist_coord, float cos_t, float coord_t, float azim_x, float azim_y, float phi,
        Vec<2> envelope, bool in_core)
{
    const float env = envelope.x();
    Vec<2> iso = clamped_deBoor_lane(pt, dist_coord, n_knot_radial_bb);
    float energy = iso.x();
    float d_coord = iso.y();
    float d_cos = 0.f, d_azim_x = 0.f, d_azim_y = 0.f;

#ifndef __CUDACC__
    if(WITH_PARAM_DERIV) {
        int bin; float weight[4];
        clamped_deBoor_coeff_deriv(&bin, weight, dist_coord, n_knot_radial_bb);
        for(int i=0; i<4; ++i) d_param[bin+i] += param_weight*weight[i];
    }
#endif

    const float dcos_dc = cosine_coord_deriv(cos_t);
    for(int k=0; k<n_product_bb; ++k) {
        const float* q = pt + n_knot_radial_bb + k*product_width_bb;

        Vec<2> radial = clamped_deBoor_lane(q+off_bb_radial, dist_coord, n_knot_radial_bb);
        Vec<2> polar  = bounded_deBoor_lane(q+off_bb_polar,  coord_t,    n_knot_cosine);
        AzimuthFactor azim = damped_azimuth(q+off_bb_azimuth, azim_x, azim_y, phi);

        float angular = polar.x()*azim.value;
        float mean_c = 0.f, mean = 0.f;
        if(in_core) {
            mean_c = cosine_mean(q+off_bb_polar);
            mean = mean_c*azim.mean;
        }

        float core = env*angular + (1.f - env)*mean;
        energy  += radial.x()*core;
        d_coord += radial.y()*core + radial.x()*envelope.y()*(angular - mean);

        float scale = radial.x()*env;
        d_cos    += scale*polar.y()*dcos_dc*azim.value;
        float through = scale*polar.x();
        d_azim_x += through*azim.d_x;
        d_azim_y += through*azim.d_y;

#ifndef __CUDACC__
        if(WITH_PARAM_DERIV) {
            float* dq = d_param + n_knot_radial_bb + k*product_width_bb;
            int bin; float weight[4];

            clamped_deBoor_coeff_deriv(&bin, weight, dist_coord, n_knot_radial_bb);
            for(int i=0; i<4; ++i) dq[off_bb_radial+bin+i] += param_weight*weight[i]*core;

            float gauge = param_weight*radial.x()*(1.f - env);
            bounded_deBoor_coeff_deriv(&bin, weight, coord_t, n_knot_cosine);
            float w_scale = param_weight*scale;
            for(int i=0; i<4; ++i) dq[off_bb_polar+bin+i] += w_scale*azim.value*weight[i];
            if(in_core) {
                float rest_mean = gauge*azim.mean;
                for(int i=0; i<n_knot_cosine; ++i) dq[off_bb_polar+i] += rest_mean*cosine_mean_weight(i);
            }

            const float scale_az = n_knot_azimuth/two_pi;
            const float flat = 1.f/n_knot_azimuth;
            const float sin2 = azim_x*azim_x + azim_y*azim_y;
            const float w_through = param_weight*through;
            int index[4]; float basis[4], slope[4];
            periodic_deBoor_basis(index, basis, slope, n_knot_azimuth, (phi + 0.5f*two_pi)*scale_az);
            for(int i=0; i<n_knot_azimuth; ++i)
                dq[off_bb_azimuth+i] += w_through*(1.f - sin2)*flat;
            for(int i=0; i<4; ++i) dq[off_bb_azimuth+index[i]] += w_through*sin2*basis[i];
            if(in_core) {
                float rest_mean = gauge*mean_c*flat;
                for(int i=0; i<n_knot_azimuth; ++i) dq[off_bb_azimuth+i] += rest_mean;
            }
        }
#endif
    }

    d_coord_out  = d_coord;
    d_cos_out    = d_cos;
    d_azim_x_out = d_azim_x;
    d_azim_y_out = d_azim_y;
    return energy;
}

//! \brief One BB-SC edge: spherical backbone bead x1 = (bb_pos, h) against framed side-chain bead x2 = (pos, dir, normal)
//!
//! Each residue class carries three BB-SC tables (unpaired h=0, half-paired h=0.5, fully paired h=1) blended
//! smoothly by the quadratic Bernstein basis w = ((1-h)^2, 2h(1-h), h^2).  The derivative dE/dh flows back into
//! `cg_bb_bead` and on to `protein_hbond`, so burying an unpaired backbone in a hydrophobic core automatically
//! penalizes it relative to an H-bonded backbone with no trained parameters and no secondary-structure labels.
template <bool WITH_PARAM_DERIV>
UPSIDE_HD inline float bb_sc_edge(Vec<4> &d1, Vec<9> &d2, float* d_param, const float* p,
        const Vec<4> &x1, const Vec<9> &x2)
{
    const float inv_dx = 1.f/knot_spacing_ang;
    Vec<3> dir = extract<3,6>(x2), nrm = extract<6,9>(x2);
    Vec<3> side = cross(dir, nrm);

    Vec<3> displace   = extract<0,3>(x1) - extract<0,3>(x2);  // vector from SC bead to BB bead
    float  dist2      = mag2(displace);
    float  inv_dist   = rsqrt(dist2);
    float  dist_coord = dist2*inv_dist*inv_dx;
    Vec<3> u          = inv_dist*displace;

    float cos_t  = dot(u, dir);
    float coord_t = cosine_coord(cos_t);
    float azim_x = dot(u, nrm);
    float azim_y = dot(u, side);
    float phi    = atan2f(azim_y, azim_x);

    const bool in_core = dist_coord < 1.f;
    Vec<2> envelope = core_envelope(dist_coord);

    float h = x1[3];
    float omh = 1.f - h;
    float w[3]  = {omh*omh, 2.f*h*omh, h*h};
    float dw[3] = {-2.f*omh, 2.f*(1.f - 2.f*h), 2.f*h};

#ifndef __CUDACC__
    if(WITH_PARAM_DERIV) {
        for(int i=0; i<n_param_bb_triplet; ++i) d_param[i] = 0.f;
    }
#endif

    float energy = 0.f, d_h = 0.f;
    float d_coord = 0.f, d_cos = 0.f, d_azim_x = 0.f, d_azim_y = 0.f;
    for(int m=0; m<3; ++m) {
        float dc, dt, dx, dy;
        float e_m = bb_sc_single_eval<WITH_PARAM_DERIV>(
                dc, dt, dx, dy,
                WITH_PARAM_DERIV ? (d_param + m*n_param_bb_single) : nullptr, w[m],
                p + m*n_param_bb_single,
                dist_coord, cos_t, coord_t, azim_x, azim_y, phi, envelope, in_core);
        energy   += w[m]*e_m;
        d_h      += dw[m]*e_m;
        d_coord  += w[m]*dc;
        d_cos    += w[m]*dt;
        d_azim_x += w[m]*dx;
        d_azim_y += w[m]*dy;
    }

    Vec<3> sens_u = d_cos*dir + d_azim_x*nrm + d_azim_y*side;
    Vec<3> d_displace = (d_coord*inv_dx)*u + inv_dist*(sens_u - dot(sens_u, u)*u);

    store<0,3>(d1, d_displace);
    d1[3] = d_h;

    store<0,3>(d2, -d_displace);
    store<3,6>(d2, d_cos*u + d_azim_y*cross(nrm, u));
    store<6,9>(d2, d_azim_x*u + d_azim_y*cross(u, dir));

    return energy;
}

#ifndef __CUDACC__
template <int ND1, int ND2, float KERNEL(Vec<ND1>&, Vec<ND2>&, float*, const float*, const Vec<ND1>&, const Vec<ND2>&)>
inline Float4 four_lanes_asym(Vec<ND1,Float4> &d1, Vec<ND2,Float4> &d2, EdgeParams<Float4> p,
        const Vec<ND1,Float4> &x1, const Vec<ND2,Float4> &x2)
{
    alignas(16) float energy[4];
    alignas(16) float sens1[ND1][4], sens2[ND2][4];
    for(int lane=0; lane<4; ++lane) {
        Vec<ND1> c1, s1;
        Vec<ND2> c2, s2;
        for(int d=0; d<ND1; ++d) c1[d] = extract_float(x1[d], lane);
        for(int d=0; d<ND2; ++d) c2[d] = extract_float(x2[d], lane);
        energy[lane] = KERNEL(s1,s2, nullptr, p.p[lane], c1,c2);
        for(int d=0; d<ND1; ++d) sens1[d][lane] = s1[d];
        for(int d=0; d<ND2; ++d) sens2[d][lane] = s2[d];
    }
    for(int d=0; d<ND1; ++d) d1[d] = Float4(sens1[d]);
    for(int d=0; d<ND2; ++d) d2[d] = Float4(sens2[d]);
    return Float4(energy);
}

//! \brief A host edge group, four edges at once, as four calls of one scalar kernel
//!
//! The device evaluates one edge per thread and calls the kernel directly, so this is the host's side of
//! the single-kernel choice `short_pair_edge` explains.  Both engines therefore run the same arithmetic
//! in the same order and agree bit for bit.
template <int ND, float KERNEL(Vec<ND>&, Vec<ND>&, float*, const float*, const Vec<ND>&, const Vec<ND>&)>
inline Float4 four_lanes(Vec<ND,Float4> &d1, Vec<ND,Float4> &d2, EdgeParams<Float4> p,
        const Vec<ND,Float4> &x1, const Vec<ND,Float4> &x2)
{
    alignas(16) float energy[4];
    alignas(16) float sens1[ND][4], sens2[ND][4];
    for(int lane=0; lane<4; ++lane) {
        Vec<ND> c1, s1, c2, s2;
        for(int d=0; d<ND; ++d) c1[d] = extract_float(x1[d], lane);
        for(int d=0; d<ND; ++d) c2[d] = extract_float(x2[d], lane);
        energy[lane] = KERNEL(s1,s2, nullptr, p.p[lane], c1,c2);
        for(int d=0; d<ND; ++d) sens1[d][lane] = s1[d];
        for(int d=0; d<ND; ++d) sens2[d][lane] = s2[d];
    }
    for(int d=0; d<ND; ++d) d1[d] = Float4(sens1[d]);
    for(int d=0; d<ND; ++d) d2[d] = Float4(sens2[d]);
    return Float4(energy);
}
#endif

// The lane type an engine works in picks the overload: float on the device, Float4 on the host.
UPSIDE_HD inline float short_lanes(Vec<9> &d1, Vec<9> &d2, EdgeParams<float> p,
        const Vec<9> &x1, const Vec<9> &x2) {
    return short_pair_edge<false>(d1,d2, nullptr, p.p, x1,x2);
}

UPSIDE_HD inline float long_lanes(Vec<6> &d1, Vec<6> &d2, EdgeParams<float> p,
        const Vec<6> &x1, const Vec<6> &x2) {
    return long_pair_edge<false>(d1,d2, nullptr, p.p, x1,x2);
}

UPSIDE_HD inline float bb_sc_lanes(Vec<4> &d1, Vec<9> &d2, EdgeParams<float> p,
        const Vec<4> &x1, const Vec<9> &x2) {
    return bb_sc_edge<false>(d1,d2, nullptr, p.p, x1,x2);
}

#ifndef __CUDACC__
inline Float4 short_lanes(Vec<9,Float4> &d1, Vec<9,Float4> &d2, EdgeParams<Float4> p,
        const Vec<9,Float4> &x1, const Vec<9,Float4> &x2) {
    return four_lanes<9, short_pair_edge<false>>(d1,d2, p, x1,x2);
}

inline Float4 long_lanes(Vec<6,Float4> &d1, Vec<6,Float4> &d2, EdgeParams<Float4> p,
        const Vec<6,Float4> &x1, const Vec<6,Float4> &x2) {
    return four_lanes<6, long_pair_edge<false>>(d1,d2, p, x1,x2);
}

inline Float4 bb_sc_lanes(Vec<4,Float4> &d1, Vec<9,Float4> &d2, EdgeParams<Float4> p,
        const Vec<4,Float4> &x1, const Vec<9,Float4> &x2) {
    return four_lanes_asym<4, 9, bb_sc_edge<false>>(d1,d2, p, x1,x2);
}
#endif

}

//! The CG-DM short-range side-chain pair interaction: one table per *ordered* pair of bead types, read
//! inside belief propagation out to 7 A on the rotamer states' own beads.
struct CGShortPairInteraction {
    constexpr static bool  symmetric = true;
    //! Belief propagation runs on log-probabilities for this kernel.  CG-DM's repulsive core reaches
    //! 1,243 E_up (`upside4/findings.md` 4.20), so a rotamer-pair energy spread of 87 E_up, which
    //! ubiquitin's native basin already carries, sends a linear float32 message to zero in every entry and
    //! the belief it multiplies has nothing left to normalize (`upside4/findings.md` 4.24, 4.25).  In logs
    //! the same message is a finite vector of large negative numbers and no rotamer is lost.
    constexpr static bool  log_domain = true;
    constexpr static int   n_param = cg_pair::n_param_short, n_dim1 = 9, n_dim2 = 9, simd_width = 1;

    static float cutoff(const float* p) {
        // the radial tables are flat at their last knot and the end condition holds them at zero there
        return (cg_pair::n_knot_radial_short-2-1e-6)*cg_pair::knot_spacing_ang;
    }

    template <typename I>  // Int4 on the CPU, int on the device
    UPSIDE_HD static I acceptable_id_pair(const I& id1, const I& id2) {
        return id1 != id2;  // sequence ids: the beads of one residue do not pair
    }

    //! The host instantiates `S = Float4`, four edges at a time; the device instantiates `S = float`,
    //! one edge per thread.  Both reach the same scalar kernel (`cg_pair::four_lanes`).
    template <typename S>
    UPSIDE_HD static S compute_edge(Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2, EdgeParams<S> p,
            const Vec<n_dim1,S> &x1, const Vec<n_dim2,S> &x2) {
        return cg_pair::short_lanes(d1,d2, p, x1,x2);
    }

#ifndef __CUDACC__
    static void param_deriv(Vec<n_param> &d_param, const float* p,
            const Vec<n_dim1> &x1, const Vec<n_dim2> &x2) {
        Vec<n_dim1> d1;
        Vec<n_dim2> d2;
        cg_pair::short_pair_edge<true>(d1,d2, &d_param[0], p, x1,x2);
    }
#endif

    //! \brief Does the table of the exchanged pair of bead types stand for the same energy?
    //!
    //! `interaction_param` covers both orders of a bead-type pair while the force field stores one table
    //! per unordered pair, so the two halves must agree.  A product's two angular blocks read the two
    //! beads in order, so the mirror of a block is that block with `polar_a` and `polar_b`, and
    //! `azimuth_a` and `azimuth_b`, exchanged.  The exchange may land either on the same product or on
    //! that product's partner, and both are legitimate (`upside4/findings.md` 4.18):
    //!
    //!   * **direct**, the mirror of product k is product k.  Every heterotypic pair is built this way,
    //!     and so is a homotypic pair of a form with an odd number of products, whose products are each
    //!     separately symmetric.
    //!   * **crossed**, the mirror of product 2m is product 2m+1 and back.  A homotypic F4b pair is
    //!     built this way, so that one product can carry a T-shaped dimer and its partner the mirror
    //!     image, which tying inside a product forbids.
    //!
    //! Either makes the multiset of products invariant under the exchange, so the summed energy is
    //! symmetric.  A block that is neither is refused by returning false, not by throwing: a throw from
    //! inside the first test would make the second unreachable.
    static bool is_compatible(const float* p1, const float* p2) {
        for(int i=0; i<cg_pair::off_product; ++i) if(p1[i] != p2[i]) return false;

        const int width = cg_pair::product_width_short;
        for(int m=0; m<cg_pair::n_product_short; m+=2) {
            bool direct = true, crossed = true;
            for(int k=m; k<m+2; ++k) {
                const int base    = cg_pair::off_product + k*width;
                const int partner = cg_pair::off_product + (k^1)*width;
                for(int i=0; i<width; ++i) {
                    const int mirror = cg_pair::exchanged_within_product(i);
                    if(p1[base+i] != p2[base   +mirror]) direct  = false;
                    if(p1[base+i] != p2[partner+mirror]) crossed = false;
                }
            }
            if(!direct && !crossed) return false;
        }
        return true;
    }
};

//! The CG-DM long-range side-chain pair interaction: one table per *ordered* pair of residue types, read
//! out to 17.5 A on the bead a residue's rotamer states merge to, outside belief propagation.  It runs
//! once per residue pair where the short-range table runs once per state pair, which for ARG-ARG is one
//! edge against thirty-six.
struct CGLongPairInteraction {
    constexpr static bool  symmetric = true;
    constexpr static int   n_param = cg_pair::n_param_long, n_dim1 = 6, n_dim2 = 6, simd_width = 1;

    static float cutoff(const float* p) {
        return (cg_pair::n_knot_radial_long-2-1e-6)*cg_pair::knot_spacing_ang;
    }

    template <typename I>  // Int4 on the CPU, int on the device
    UPSIDE_HD static I acceptable_id_pair(const I& id1, const I& id2) {
        return id1 != id2;  // one bead per residue, so this excludes a residue pairing with itself
    }

    //! One scalar kernel for both engines, as `CGShortPairInteraction` explains
    template <typename S>
    UPSIDE_HD static S compute_edge(Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2, EdgeParams<S> p,
            const Vec<n_dim1,S> &x1, const Vec<n_dim2,S> &x2) {
        return cg_pair::long_lanes(d1,d2, p, x1,x2);
    }

#ifndef __CUDACC__
    static void param_deriv(Vec<n_param> &d_param, const float* p,
            const Vec<n_dim1> &x1, const Vec<n_dim2> &x2) {
        Vec<n_dim1> d1;
        Vec<n_dim2> d2;
        cg_pair::long_pair_edge<true>(d1,d2, &d_param[0], p, x1,x2);
    }
#endif

    //! The long form is one product, so the mirror of a block is that block with its two polar tables
    //! exchanged and there is no crossed branch to take: a product can only pair with itself.
    static bool is_compatible(const float* p1, const float* p2) {
        for(int i=0; i<cg_pair::off_long_polar_a; ++i) if(p1[i] != p2[i]) return false;
        for(int i=0; i<cg_pair::n_knot_cosine; ++i) {
            if(p1[cg_pair::off_long_polar_a+i] != p2[cg_pair::off_long_polar_b+i]) return false;
            if(p1[cg_pair::off_long_polar_b+i] != p2[cg_pair::off_long_polar_a+i]) return false;
        }
        return true;
    }
};

//! The CG-DM side-chain to backbone (BB-SC) interaction: spherical backbone bead x1 = (bb_com, h)
//! against framed side-chain rotamer bead x2 = (pos, dir, normal), out to 15.4 A, feeding into
//! `cg_pair_short` as a 1-body energy on every rotamer state (no extra belief-propagation edges).
struct CGBBSCInteraction {
    constexpr static bool  symmetric = false;
    constexpr static int   n_param = cg_pair::n_param_bb_triplet, n_dim1 = 4, n_dim2 = 9, simd_width = 1;

    static float cutoff(const float* p) {
        return (cg_pair::n_knot_radial_bb-2-1e-6)*cg_pair::knot_spacing_ang;
    }

    template <typename I>  // Int4 on the CPU, int on the device
    UPSIDE_HD static I acceptable_id_pair(const I& id1, const I& id2) {
        auto sequence_exclude = I(1);  // exclude i,i and i,i+-1 (MARTINI 1-3 bonded BB-BB-SC neighbors)
        return (sequence_exclude < id1-id2) | (sequence_exclude < id2-id1);
    }

    template <typename S>
    UPSIDE_HD static S compute_edge(Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2, EdgeParams<S> p,
            const Vec<n_dim1,S> &x1, const Vec<n_dim2,S> &x2) {
        return cg_pair::bb_sc_lanes(d1,d2, p, x1,x2);
    }

#ifndef __CUDACC__
    static void param_deriv(Vec<n_param> &d_param, const float* p,
            const Vec<n_dim1> &x1, const Vec<n_dim2> &x2) {
        Vec<n_dim1> d1;
        Vec<n_dim2> d2;
        cg_pair::bb_sc_edge<true>(d1,d2, &d_param[0], p, x1,x2);
    }
#endif

    static bool is_compatible(const float* p1, const float* p2) {return true;}
};


namespace cg_pair {

//! Stage A D2 (`upside3.md` 8.3.5) and CG-AA two-limit burial mixing: a 2D clamped cubic B-spline
//! E(r_ij, N_bar) over pair separation r_ij in [0, 10.5] A (17 knots at 0.7 A) and mean prior-weighted
//! residue burial density N_bar = 0.5*(N_i + N_j) in [0, 6] (6 knots at dN = 2.0, inv_dN = 0.5).
constexpr static const int n_knot_density_r = 17;  // (17 - 2) * 0.7 A = 10.5 A
constexpr static const int n_knot_density_n = 6;   // (6 - 3) * 2.0 = 6.0 density units
constexpr static const float density_inv_dn = 0.5f;
constexpr static const int n_param_density  = n_knot_density_r * n_knot_density_n;  // 102

template <bool WITH_PARAM_DERIV>
UPSIDE_HD inline float density_pair_edge(Vec<4> &d1, Vec<4> &d2, float* d_param, const float* p,
        const Vec<4> &x1, const Vec<4> &x2)
{
    const float inv_dx = 1.f/knot_spacing_ang;
    Vec<3> displace = extract<0,3>(x1) - extract<0,3>(x2);
    float dist2 = mag2(displace);
    float inv_dist = rsqrt(dist2);
    float u = dist2*inv_dist*inv_dx;
    float n_bar = 0.5f*(x1[3] + x2[3]);
    float v = n_bar*density_inv_dn + 1.f;

    int ir0, in0;
    float br[4], dbr[4], bn[4], dbn[4];
    clamped_deBoor_basis_and_deriv(ir0, br, dbr, u, n_knot_density_r);
    clamped_deBoor_basis_and_deriv(in0, bn, dbn, v, n_knot_density_n);

#ifndef __CUDACC__
    if(WITH_PARAM_DERIV) {
        for(int i=0; i<n_param_density; ++i) d_param[i] = 0.f;
    }
#endif

    float energy = 0.f, du = 0.f, dv = 0.f;
    for(int a=0; a<4; ++a) {
        const float* row = p + (ir0 + a)*n_knot_density_n + in0;
        float r_val = bn[0]*row[0] + bn[1]*row[1] + bn[2]*row[2] + bn[3]*row[3];
        float r_dv  = dbn[0]*row[0] + dbn[1]*row[1] + dbn[2]*row[2] + dbn[3]*row[3];
        energy += br[a]*r_val;
        du     += dbr[a]*r_val;
        dv     += br[a]*r_dv;
#ifndef __CUDACC__
        if(WITH_PARAM_DERIV) {
            int off = (ir0 + a)*n_knot_density_n + in0;
            for(int b=0; b<4; ++b) d_param[off + b] = br[a]*bn[b];
        }
#endif
    }

    Vec<3> d_disp = (du != 0.f) ? (du*inv_dx*inv_dist)*displace : make_zero<3>();
    float d_n = 0.5f*density_inv_dn*dv;

    store<0,3>(d1, d_disp);
    d1[3] = d_n;
    store<0,3>(d2, -d_disp);
    d2[3] = d_n;
    return energy;
}

UPSIDE_HD inline float density_lanes(Vec<4> &d1, Vec<4> &d2, EdgeParams<float> p,
        const Vec<4> &x1, const Vec<4> &x2) {
    return density_pair_edge<false>(d1,d2, nullptr, p.p, x1,x2);
}

#ifndef __CUDACC__
inline Float4 density_lanes(Vec<4,Float4> &d1, Vec<4,Float4> &d2, EdgeParams<Float4> p,
        const Vec<4,Float4> &x1, const Vec<4,Float4> &x2) {
    return four_lanes<4, density_pair_edge<false>>(d1,d2, p, x1,x2);
}
#endif

} // namespace cg_pair


//! Density-switched side-chain pair interaction (Stage A D2 / CG-AA burial mixing) on `cg_residue_density`.
struct CGDensityPairInteraction {
    constexpr static const bool  symmetric = true;
    constexpr static const int   n_param = cg_pair::n_param_density, n_dim1 = 4, n_dim2 = 4, simd_width = 1;
    constexpr static const float cutoff_ang = (cg_pair::n_knot_density_r - 2)*cg_pair::knot_spacing_ang;

    static float cutoff(const float* p) {
        (void)p;
        return cutoff_ang;
    }

    template <typename I>
    UPSIDE_HD static I acceptable_id_pair(const I& id1, const I& id2) {
        return id1 != id2;
    }

    template <typename S>
    UPSIDE_HD static S compute_edge(Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2, EdgeParams<S> p,
            const Vec<n_dim1,S> &x1, const Vec<n_dim2,S> &x2) {
        return cg_pair::density_lanes(d1,d2, p, x1,x2);
    }

#ifndef __CUDACC__
    static void param_deriv(Vec<n_param> &d_param, const float* p,
            const Vec<n_dim1> &x1, const Vec<n_dim2> &x2) {
        Vec<n_dim1> d1;
        Vec<n_dim2> d2;
        cg_pair::density_pair_edge<true>(d1,d2, &d_param[0], p, x1,x2);
    }
#endif

    static bool is_compatible(const float* p1, const float* p2) {
        for(int i=0; i<n_param; ++i) if(p1[i] != p2[i]) return false;
        return true;
    }
};

#endif
