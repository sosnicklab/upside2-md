#ifndef BEAD_INTERACTION_H
#define BEAD_INTERACTION_H

#include "vector_math.h"
#include "edge_params.h"

// n_param is a constexpr member of each interaction type, which InteractionGraph takes as a template parameter,
// so the knot counts of the side-chain splines are compile-time constants
#define N_KNOT_SC_SC   12
#define N_KNOT_SC_BB   10
#define N_KNOT_ANGULAR 15
#define KNOT_SPACING    0.7f
#define KNOT_SPACING_BB 0.625f

namespace {
    // Spline coordinate of the cosine between two unit vectors.  Rounding can carry the cosine just past
    // +/-1, outside the spline's knots, so it is held to [-1,1], where the cosine of unit vectors lies.
    inline Float4 angular_coord(const Float4& cos_angle, float inv_dtheta) {
        return (min(max(cos_angle, Float4(-1.f)), Float4(1.f)) + Float4(1.f))*Float4(inv_dtheta) + Float4(1.f);
    }
    UPSIDE_HD inline float angular_coord(float cos_angle, float inv_dtheta) {
        float c = cos_angle < -1.f ? -1.f : cos_angle;  // std::min(std::max(cos_angle, -1.f), 1.f)
        c = 1.f < c ? 1.f : c;
        return (c + 1.f)*inv_dtheta + 1.f;
    }

    // S is the lane type (edge_params.h)
    template<int n_knot_angular, int n_knot, int n_dim1, int n_dim2, typename S>
        UPSIDE_HD inline S quadspline(
                Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2,
                const float inv_dtheta, const float inv_dx, EdgeParams<S> p,
                const Vec<n_dim1,S> &x1, const Vec<n_dim2,S> &x2)
        {
            S one(1.f);
            auto displace = extract<0,3>(x2)-extract<0,3>(x1);
            auto rvec1 = extract<3,6>(x1);
            auto rvec2 = extract<3,6>(x2);

            auto dist2 = mag2(displace);
            auto inv_dist = rsqrt(dist2);
            auto dist_coord = dist2*(inv_dist*S(inv_dx));
            auto displace_unitvec = inv_dist*displace;

            auto cos_cov_angle1 = dot(rvec1, displace_unitvec);
            auto cos_cov_angle2 = dot(rvec2,-displace_unitvec);

            // Spline evaluation
            auto angular_sigmoid1 = deBoor_value_and_deriv(p,  angular_coord(cos_cov_angle1, inv_dtheta));
            auto pp = p + n_knot_angular;

            auto angular_sigmoid2 = deBoor_value_and_deriv(pp, angular_coord(cos_cov_angle2, inv_dtheta));
            pp = pp + n_knot_angular;

            auto wide_cover   = clamped_deBoor_value_and_deriv(pp, dist_coord, n_knot);
            pp = pp + n_knot;

            auto narrow_cover = clamped_deBoor_value_and_deriv(pp, dist_coord, n_knot);

            // Below the first knot the clamped spline is constant, and an angular term of constant amplitude depends
            // on the direction of a vanishing displacement: no limit at r = 0 and a tangential force growing as 1/r
            // (findings 3.17).  There the amplitude goes to zero as x^2 (3 - 2x), x = dist_coord, which meets the
            // clamp's value and zero slope at x = 1.
            auto in_core = dist_coord < one;
            auto narrow_core = narrow_cover.x();
            narrow_cover.x() = ternary(in_core, dist_coord*dist_coord*(S(3.f)-S(2.f)*dist_coord)*narrow_core,
                                       narrow_core);
            narrow_cover.y() = ternary(in_core, S(6.f)*dist_coord*(one-dist_coord)*narrow_core, narrow_cover.y());

            // Partition derivatives
            auto angular_weight = angular_sigmoid1.x() * angular_sigmoid2.x();

            auto radial_deriv   = S(inv_dx    ) * (wide_cover.y() + angular_weight*narrow_cover.y());
            auto angular_deriv1 = S(inv_dtheta) * angular_sigmoid1.y()*angular_sigmoid2.x()*narrow_cover.x();
            auto angular_deriv2 = S(inv_dtheta) * angular_sigmoid1.x()*angular_sigmoid2.y()*narrow_cover.x();
            // a cosine angular_coord holds at +/-1 does not enter the energy
            angular_deriv1 = ternary((S(1.f)<cos_cov_angle1) | (cos_cov_angle1<S(-1.f)), S(0.f), angular_deriv1);
            angular_deriv2 = ternary((S(1.f)<cos_cov_angle2) | (cos_cov_angle2<S(-1.f)), S(0.f), angular_deriv2);

            auto rXX = angular_deriv1*rvec1 - angular_deriv2*rvec2;
            auto deriv_dir = inv_dist * (rXX - dot(displace_unitvec,rXX)*displace_unitvec);

            auto d_displace =    radial_deriv * displace_unitvec + deriv_dir;
            auto d_rvec1    =  angular_deriv1 * displace_unitvec;
            auto d_rvec2    = -angular_deriv2 * displace_unitvec;

            auto coverage = wide_cover.x() + angular_weight*narrow_cover.x();

            store<0,3>(d1, -d_displace);
            store<3,6>(d1,  d_rvec1);

            store<0,3>(d2, d_displace);
            store<3,6>(d2, d_rvec2);

            return coverage;
        }

#ifndef __CUDACC__  // parameter derivatives are the CPU's (upside3.md 10.2)
    template<int n_knot_angular, int n_knot, int n_param, int n_dim1, int n_dim2>
        inline void quadspline_param_deriv(
                Vec<n_param> &d_param,
                const float inv_dtheta, const float inv_dx, const float* p,
                const Vec<n_dim1> &x1, const Vec<n_dim2> &x2)
        {
            d_param = make_zero<n_param>();


            Vec<3> displace = extract<0,3>(x2)-extract<0,3>(x1);
            Vec<3> rvec1 = extract<3,6>(x1);
            Vec<3> rvec2 = extract<3,6>(x2);

            float  dist2 = mag2(displace);
            float  inv_dist = rsqrt(dist2);
            float  dist_coord = dist2*(inv_dist*inv_dx);
            Vec<3> displace_unitvec = inv_dist*displace;

            float  cos_cov_angle1 = dot(rvec1, displace_unitvec);
            float  cos_cov_angle2 = dot(rvec2,-displace_unitvec);

            Vec<2> angular_sigmoid1 = deBoor_value_and_deriv(p,                angular_coord(cos_cov_angle1, inv_dtheta));
            Vec<2> angular_sigmoid2 = deBoor_value_and_deriv(p+n_knot_angular, angular_coord(cos_cov_angle2, inv_dtheta));

            // Each spline adds into d_param: at a cosine of +1 the angular spline's last bin reaches, with
            // weight 0, the first slot of the block after its own
            // wide_cover derivative
            int starting_bin;
            float result[4];
            clamped_deBoor_coeff_deriv(&starting_bin, result, dist_coord, n_knot);
            for(int i: range(4)) d_param[2*n_knot_angular+starting_bin+i] += result[i];

            // narrow_cover derivative, with quadspline's envelope below the first knot
            float core = dist_coord*dist_coord*(3.f-2.f*dist_coord);
            clamped_deBoor_coeff_deriv(&starting_bin, result, dist_coord, n_knot);
            if(dist_coord < 1.f) for(int i: range(4)) result[i] *= core;
            for(int i: range(4))
                d_param[2*n_knot_angular+n_knot+starting_bin+i] += angular_sigmoid1.x()*angular_sigmoid2.x()*result[i];

            // angular_sigmoid derivatives
            Vec<2> narrow_cover = clamped_deBoor_value_and_deriv(p+2*n_knot_angular+n_knot, dist_coord, n_knot);
            if(dist_coord < 1.f) narrow_cover.x() *= core;

            deBoor_coeff_deriv(&starting_bin, result, angular_coord(cos_cov_angle1, inv_dtheta));
            for(int i: range(4)) d_param[starting_bin+i] += angular_sigmoid2.x()*narrow_cover.x()*result[i];

            deBoor_coeff_deriv(&starting_bin, result, angular_coord(cos_cov_angle2, inv_dtheta));
            for(int i: range(4))
                d_param[n_knot_angular+starting_bin+i] += angular_sigmoid1.x()*narrow_cover.x()*result[i];
        }
#endif

    constexpr static const int n_bit_rotamer = 4; // max number of rotamers is 2**n_bit_rotamer
}

    struct PosQuadSplineInteraction {
        // radius scale angular_width angular_scale
        // first group is donors; second group is acceptors

        constexpr static bool  symmetric = true;
        //! The trained side-chain tables have no repulsive core steep enough to underflow a linear-probability
        //! float32 belief propagation, so this kernel keeps that solver (`rotamer.cpp`, `NodeHolder<false>`).
        constexpr static bool  log_domain = false;
        constexpr static int   n_knot = N_KNOT_SC_SC, n_knot_angular=N_KNOT_ANGULAR;
        constexpr static int   n_param=2*n_knot_angular+2*n_knot, n_dim1=6, n_dim2=6, simd_width=1;
        constexpr static float inv_dx = 1.f/KNOT_SPACING, inv_dtheta = (n_knot_angular-3)/2.f;

        static float cutoff(const float* p) {
            return (n_knot-2-1e-6)/inv_dx;  // 1e-6 insulates from roundoff
        }

        template <typename I>  // Int4 on the CPU, int on the device
        UPSIDE_HD static I acceptable_id_pair(const I& id1, const I& id2) {
            return id1 != id2;  // sequence ids: the beads of one residue do not pair
        }

        template <typename S>
        UPSIDE_HD static S compute_edge(Vec<n_dim1,S> &d1, Vec<n_dim2,S> &d2, EdgeParams<S> p,
                const Vec<n_dim1,S> &sc_pos1, const Vec<n_dim2,S> &sc_pos2) {
            return quadspline<n_knot_angular, n_knot>(d1,d2, inv_dtheta,inv_dx,p, sc_pos1,sc_pos2);
        }

#ifndef __CUDACC__
        static void param_deriv(Vec<n_param> &d_param, const float* p,
                const Vec<n_dim1> &sc_pos1, const Vec<n_dim2> &sc_pos2) {
            quadspline_param_deriv<n_knot_angular, n_knot>(d_param, inv_dtheta,inv_dx,p, sc_pos1,sc_pos2);
        }
#endif

        static bool is_compatible(const float* p1, const float* p2) {
            for(int nka: range(n_knot_angular))
                if(p1[nka]!=p2[nka+n_knot_angular] || p1[nka+n_knot_angular]!=p2[nka])
                    throw std::string("bad angular match");
            for(int nk: range(2*n_knot))
                if(p1[2*n_knot_angular + nk] != p2[2*n_knot_angular + nk])
                    return false;

            return true;
        }
};

typedef PosQuadSplineInteraction preferred_bead_type;

#endif
