#ifndef SPLINE_H
#define  SPLINE_H

#include <algorithm>
#include <random>
#include <vector>
#include <cstring>
#include "vector_math.h"
#include "Float4.h"

//! \brief Compute polynomial coefficients from periodic data
//!
//! Computes data in polynomial representation, where
//! each segment of the spline is represented by coefficients
//! for ax^3+bx^2+cx+d
void solve_periodic_1d_spline(
        int n,                //!< number of data points
        double* coefficients, //!< [out] coefficients, length 4*n
        const double* data,   //!< [in] data points to fit with spline, length n
        double* temp_storage  //!< [out] scratch storage for the fitting algorithm, length 8*n
        );

//! \brief Compute polynomial coefficients from data for clamped spline
//!
//! Computes data in polynomial representation, where
//! each segment of the spline is represented by coefficients
//! for ax^3+bx^2+cx+d.  Clamped spline means that the derivative
//! of the spline is given on both ends, per grid spacing.
void solve_clamped_1d_spline(
        int n, 
        double* coefficients, // length 4*(n-1)
        const double* data,   // length n
        double left_slope,    // derivative at x = 0
        double right_slope,   // derivative at x = n-1
        double* temp_storage);// length 4*n

//! \brief Compute bspline coefficients from data for clamped spline
//!
//! Computes data in bspline coefficient representation, where
//! each of the values represents the scale factor for a single
//! B-spline centered at that knot.  Clamped spline means that the derivative
//! of the spline is zero on both ends.
void solve_clamped_1d_spline_for_bsplines(
        int n_coeff, 
        double* coefficients, // length n_coeff
        const double* data,   // length n_coeff-2
        double* temp_storage);// length 3*n_coeff


//! \brief Compute polynomial coefficients for 2d periodic data
//!
//! Computes data in polynomial representation, where
//! each segment of the spline is represented by the 16 coefficients
//! necessary for a 3d bicubic polynomial.
void solve_periodic_2d_spline(
        int nx, int ny,
        double* coefficients, // length (nx,ny,4,4) row-major
        const double* data,   // length (nx,ny), row-major
        double* temp_storage);// length (nx+8)*(ny+8)*4


//! \brief Evaluate 2d polynomial in polynomial representation to get value and deriv
template<typename T>
UPSIDE_HD inline void spline_value_and_deriv(T &value, T &dx, T &dy, const T* c, T fx, T fy) {
    T fx2 = fx*fx; 
    T fx3 = fx*fx2;

    T fy2 = fy*fy;

    T vx0 = c[ 0] + fy*(c[ 1] + fy*(c[ 2] + fy*c[ 3]));
    T vx1 = c[ 4] + fy*(c[ 5] + fy*(c[ 6] + fy*c[ 7]));
    T vx2 = c[ 8] + fy*(c[ 9] + fy*(c[10] + fy*c[11]));
    T vx3 = c[12] + fy*(c[13] + fy*(c[14] + fy*c[15]));

    // T vy0 = c[ 0] + fx*(c[ 4] + fx*(c[ 8] + fx*c[12]));
    T vy1 = c[ 1] + fx*(c[ 5] + fx*(c[ 9] + fx*c[13]));
    T vy2 = c[ 2] + fx*(c[ 6] + fx*(c[10] + fx*c[14]));
    T vy3 = c[ 3] + fx*(c[ 7] + fx*(c[11] + fx*c[15]));

    dx    = vx1 + T(2.f)*fx*vx2 + T(3.f)*fx2*vx3;
    dy    = vy1 + T(2.f)*fy*vy2 + T(3.f)*fy2*vy3;
    value = vx0 + fx*vx1 + fx2*vx2 + fx3*vx3;
}

//! \brief Evaluate 1d polynomial in polynomial representation to get value and deriv
template<typename T>
UPSIDE_HD inline void spline_value_and_deriv(T result[2], const T* c, T fx) {
    T fx2 = fx*fx; 
    T fx3 = fx*fx2;
    
    result[0] =           c[1] + T(2.f)*fx *c[2] + T(3.f)*fx2*c[3]; // deriv
    result[1] = c[0] + fx*c[1] +        fx2*c[2] +        fx3*c[3]; // value
}

//! \brief The de Boor recursion of a uniform cubic B-spline on the 4 coefficients around a point (value and deriv)
//!
//! The value is returned in the zeroth component and the derivative is returned in the first component.  S is
//! Float4, four evaluations at a time, or float.
template <typename S>
UPSIDE_HD inline Vec<2,S> uniform_deBoor_algorithm(
    const S& c00, const S& c01, const S& c02, const S& c03,
    const S& excess)
    // excess should be on [0,1]
{
    auto one = S(1.f);

    auto yu1 = excess + S(2.f);
    auto yu2 = excess + one;
    auto yu3 = excess;

    auto frac13 = S(1.f/3.f);
    auto alpha11 = frac13*yu1;
    auto alpha12 = frac13*yu2;
    auto alpha13 = frac13*yu3;

    auto c11 = fmadd(one-alpha11,c00, alpha11*c01);
    auto d11 = c01 - c00;  // deriv coeffs for spline of order 2
    auto c12 = fmadd(one-alpha12,c01, alpha12*c02);
    auto d12 = c02 - c01;
    auto c13 = fmadd(one-alpha13,c02, alpha13*c03);
    auto d13 = c03 - c02;

    auto frac12 = S(1.f/2.f);
    auto alpha22 = frac12*yu2;
    auto alpha23 = frac12*yu3;

    auto c22 = fmadd(one-alpha22,c11, alpha22*c12);
    auto d22 = fmadd(one-alpha22,d11, alpha22*d12);
    auto c23 = fmadd(one-alpha23,c12, alpha23*c13);
    auto d23 = fmadd(one-alpha23,d12, alpha23*d13);

    auto alpha33 = yu3;

    auto c33 = fmadd(one-alpha33,c22, alpha33*c23);
    auto d33 = fmadd(one-alpha33,d22, alpha33*d23);

    return make_vec2(c33, d33);
}

//! \brief Left side clamping value for clamped spline
//!
//! For clamping with derivative continuity, you should really have
//! bspline_coeff[0] == bspline_coeff[2]
UPSIDE_HD inline float clamped_spline_left(const float* bspline_coeff, int n_coeff) {
    return (1.f/6.f)*bspline_coeff[0] + 
           (2.f/3.f)*bspline_coeff[1] + 
           (1.f/6.f)*bspline_coeff[2];
}

//! \brief Right side clamping value for clamped spline
//!
//! For clamping with derivative continuity, you should really have
//! bspline_coeff[n_coeff-3] == bspline_coeff[n_coeff-1]
UPSIDE_HD inline float clamped_spline_right(const float* bspline_coeff, int n_coeff) {
    return (1.f/6.f)*bspline_coeff[n_coeff-3] +
           (2.f/3.f)*bspline_coeff[n_coeff-2] +
           (1.f/6.f)*bspline_coeff[n_coeff-1];
}

//! \brief Value and derivative of a *periodic* uniform cubic B-spline
//!
//! The coefficients close on themselves: coefficient j wraps modulo n_coeff, so the spline has no end
//! condition and every coefficient is free.  This is the azimuth table of the CG-DM pair forms, an angle
//! on [-pi, pi) whose two ends are the same place, and it matches `AzimuthSpline.design` in
//! `py/cg_pair_forms.py` weight for weight.
//!
//! x is in units of the knot spacing and may be anywhere in [0, n_coeff]; the wrap covers both ends, so a
//! caller does not have to fold an angle that lands exactly on pi.  The derivative returned is with
//! respect to x, so a caller working in the angle multiplies by n_coeff/(2 pi).
//!
//! The four coefficients a point reads wrap modulo n_coeff, so they are not contiguous at the seam and the
//! four-lane evaluators below, which load four consecutive floats, cannot be used on this table.  The basis
//! is therefore written once here and the value, the derivative and the coefficient derivative all read it.
UPSIDE_HD inline void periodic_deBoor_basis(int index[4], float weight[4], float slope[4],
        int n_coeff, float x) {
    int bin = int(floorf(x));
    float t = x - bin;
    float s = 1.f - t;

    weight[0] = (1.f/6.f)*s*s*s;
    weight[1] = (1.f/6.f)*(3.f*t*t*t - 6.f*t*t + 4.f);
    weight[2] = (1.f/6.f)*(-3.f*t*t*t + 3.f*t*t + 3.f*t + 1.f);
    weight[3] = (1.f/6.f)*t*t*t;

    slope[0]  = -0.5f*s*s;
    slope[1]  =  0.5f*(3.f*t*t - 4.f*t);
    slope[2]  =  0.5f*(-3.f*t*t + 2.f*t + 1.f);
    slope[3]  =  0.5f*t*t;

    for(int k=0; k<4; ++k) {
        int j = (bin - 1 + k) % n_coeff;
        index[k] = j<0 ? j+n_coeff : j;
    }
}

UPSIDE_HD inline Vec<2> periodic_deBoor_value_and_deriv(const float* bspline_coeff, int n_coeff, float x) {
    int index[4];
    float weight[4], slope[4];
    periodic_deBoor_basis(index, weight, slope, n_coeff, x);

    float value = 0.f, deriv = 0.f;
    for(int k=0; k<4; ++k) {
        value += weight[k]*bspline_coeff[index[k]];
        deriv += slope [k]*bspline_coeff[index[k]];
    }
    return make_vec2(value, deriv);
}

//! \brief The mean of a periodic uniform cubic B-spline over its whole period
//!
//! The periodic cubic B-splines are a partition of unity on a uniform knot vector, so the mean is the
//! mean of the coefficients.  This is the `P_bar` the azimuth damping pulls toward, and making it exact
//! is what lets a product's gauge factorise at every polar angle (`upside4/findings.md` 4.17).
UPSIDE_HD inline float periodic_spline_mean(const float* bspline_coeff, int n_coeff) {
    float total = 0.f;
    for(int j=0; j<n_coeff; ++j) total += bspline_coeff[j];
    return total/n_coeff;
}

//! \brief Basis weights and derivatives of a clamped uniform cubic B-spline at scalar coordinate `x`
//!
//! Matches `clamped_deBoor_value_and_deriv` everywhere (clamped flat for x <= 1 and x >= n_coeff-2,
//! no off-the-end index at x == n_coeff-2), returning the 4 active knot weights `b[0..3]` and their
//! x-derivatives `db[0..3]` starting at `starting_bin` in `[0, n_coeff-4]`.
UPSIDE_HD inline void clamped_deBoor_basis_and_deriv(
        int& starting_bin, float b[4], float db[4], float x, int n_coeff)
{
    const float max_x = float(n_coeff - 2);
    if(x <= 1.f) {
        starting_bin = 0;
        b[0] = 1.f/6.f; b[1] = 2.f/3.f; b[2] = 1.f/6.f; b[3] = 0.f;
        db[0] = 0.f;    db[1] = 0.f;    db[2] = 0.f;    db[3] = 0.f;
        return;
    }
    if(x >= max_x) {
        starting_bin = n_coeff - 4;
        b[0] = 0.f;     b[1] = 1.f/6.f; b[2] = 2.f/3.f; b[3] = 1.f/6.f;
        db[0] = 0.f;    db[1] = 0.f;    db[2] = 0.f;    db[3] = 0.f;
        return;
    }
    int bin = int(x);
    if(bin > n_coeff - 3) bin = n_coeff - 3;
    float t  = x - float(bin);
    float om = 1.f - t;
    float t2 = t*t;
    float t3 = t2*t;
    starting_bin = bin - 1;
    b[0]  = (1.f/6.f)*om*om*om;
    b[1]  = (1.f/6.f)*(3.f*t3 - 6.f*t2 + 4.f);
    b[2]  = (1.f/6.f)*(-3.f*t3 + 3.f*t2 + 3.f*t + 1.f);
    b[3]  = (1.f/6.f)*t3;
    db[0] = -0.5f*om*om;
    db[1] =  1.5f*t2 - 2.f*t;
    db[2] = -1.5f*t2 + t + 0.5f;
    db[3] =  0.5f*t2;
}

#ifndef __CUDACC__  // the evaluators below work in Float4, which device files cannot instantiate
//! \brief Evaluate 1d polynomial in B-spline basis to get value and deriv
//!
//! Uses the de Boor algorithm for splines in the B-spline representation.  The 
//! value is returned in the zeroth component and the derivative is returned in the
//! first component.  This function computes a single spline evaluation at a time.
inline Vec<2> deBoor_value_and_deriv(const float* bspline_coeff, const float x) {
    // this function assumes that endpoint conditions (say x<=1.) have already been taken care of
    // the first spline is centered at -1
    // return is value then derivative

    int x_bin = int(x); // must be at least 1
    Float4 y = Float4(x-x_bin);

    Float4 c0(bspline_coeff+(x_bin-1), Alignment::unaligned);
    // let's do value first

    // leftmost value of u is unused
    alignas(16) const float u[4] = {0.f, -2.f, -1.f, 0.f};
    Float4 yu = y - Float4(u);
    Float4 one = Float4(1.f);

    Float4 alpha1 = Float4(1.f/3.f) * yu;
    Float4 c1 = (one-alpha1)*c0.right_rotate() + alpha1*c0;

    Float4 alpha2 = Float4(1.f/2.f) * yu;
    Float4 c2 = (one-alpha2)*c1.right_rotate() + alpha2*c1;

    Float4 alpha3 =                   yu;
    Float4 c3 = (one-alpha3)*c2.right_rotate() + alpha3*c2;

    // now let's do derivatives
    Float4 d1 = c0 - c0.right_rotate();  // coeffs for spline of order 2
    Float4 d2 = (one-alpha2)*d1.right_rotate() + alpha2*d1;
    Float4 d3 = (one-alpha3)*d2.right_rotate() + alpha3*d2;

    return make_vec2(c3.w(), d3.w());
}

inline Vec<2> deBoor_value_and_deriv(const std::vector<float>& bspline_coeff, const float x) {

    int x_bin = int(x); // must be at least 1
    Float4 y = Float4(x-x_bin);

    Float4 c0(&(bspline_coeff[x_bin-1]), Alignment::unaligned);
    // let's do value first

    // leftmost value of u is unused
    alignas(16) const float u[4] = {0.f, -2.f, -1.f, 0.f};
    Float4 yu = y - Float4(u);
    Float4 one = Float4(1.f);

    Float4 alpha1 = Float4(1.f/3.f) * yu;
    Float4 c1 = (one-alpha1)*c0.right_rotate() + alpha1*c0;

    Float4 alpha2 = Float4(1.f/2.f) * yu;
    Float4 c2 = (one-alpha2)*c1.right_rotate() + alpha2*c1;

    Float4 alpha3 =                   yu;
    Float4 c3 = (one-alpha3)*c2.right_rotate() + alpha3*c2;

    // now let's do derivatives
    Float4 d1 = c0 - c0.right_rotate();  // coeffs for spline of order 2
    Float4 d2 = (one-alpha2)*d1.right_rotate() + alpha2*d1;
    Float4 d3 = (one-alpha3)*d2.right_rotate() + alpha3*d2;

    return make_vec2(c3.w(), d3.w());
}

//! \brief Evaluate 1d polynomial in B-spline basis to get value and deriv (Float4)
//!
//! Uses the de Boor algorithm for splines in the B-spline representation.  The 
//! value is returned in the zeroth component and the derivative is returned in the
//! first component.  This function computes four spline evaluation at a time.
//!
//! This function assumes that endpoint conditions (say x<=1.) have already been taken care of.
//! The first spline is centered at -1.
inline Vec<2,Float4> deBoor_value_and_deriv(const float* bspline_coeff[4], const Float4& x) {

    Int4 x_bin = x.truncate_to_int();  // must be at least 1
    Float4 y = x - x.round<_MM_FROUND_TO_ZERO>();

    // Read the coefficients for each slot then transpose to prepare
    //   for vertical simd
    Float4 c00(bspline_coeff[0]-1 + x_bin.x(), Alignment::unaligned);
    Float4 c01(bspline_coeff[1]-1 + x_bin.y(), Alignment::unaligned);
    Float4 c02(bspline_coeff[2]-1 + x_bin.z(), Alignment::unaligned);
    Float4 c03(bspline_coeff[3]-1 + x_bin.w(), Alignment::unaligned);
    transpose4(c00,c01,c02,c03);

    return uniform_deBoor_algorithm(c00,c01,c02,c03, y);
}

inline float clamped_spline_left(const std::vector<float>& bspline_coeff, int n_coeff) {
    return (1.f/6.f)*bspline_coeff[0] + 
           (2.f/3.f)*bspline_coeff[1] + 
           (1.f/6.f)*bspline_coeff[2];
}

inline float clamped_spline_right(const std::vector<float>& bspline_coeff, int n_coeff) {
    return (1.f/6.f)*bspline_coeff[n_coeff-3] + 
           (2.f/3.f)*bspline_coeff[n_coeff-2] + 
           (1.f/6.f)*bspline_coeff[n_coeff-1];
}

//! \brief Evaluate clamped spline that has n_knots
//!
//! For clamping with derivative continuity, you should really have
//! bspline_coeff[0] == bspline_coeff[2] and  bspline_coeff[n_knot-3] == bspline_coeff[n_knot-1]
inline Vec<2> clamped_deBoor_value_and_deriv(const float* bspline_coeff, const float x, int n_knot) {
    if(x<=1.f)      return make_vec2(clamped_spline_left (bspline_coeff, n_knot), 0.f);
    if(x>=n_knot-2) return make_vec2(clamped_spline_right(bspline_coeff, n_knot), 0.f);
    return deBoor_value_and_deriv(bspline_coeff, x);
}

inline Vec<2> clamped_deBoor_value_and_deriv(const std::vector<float>& bspline_coeff, const float x, int n_knot) {
    if(x<=1.f)      return make_vec2(clamped_spline_left (bspline_coeff, n_knot), 0.f);
    if(x>=n_knot-2) return make_vec2(clamped_spline_right(bspline_coeff, n_knot), 0.f);
    return deBoor_value_and_deriv(bspline_coeff, x);
}

//! \brief Float4 implementation of clamped_deBoor_value_and_deriv
inline Vec<2,Float4> clamped_deBoor_value_and_deriv(const float* bspline_coeff[4],
        const Float4& x, int n_knot) {
    auto one = Float4(1.f);
    auto too_small = x<one;
    auto too_big   = Float4(n_knot-2)<=x;
    auto clamp_mask = too_small | too_big;

    auto x_clamp = ternary(clamp_mask, one, x); // make all values in bounds to proceed with spline eval
    auto value = deBoor_value_and_deriv(bspline_coeff, x_clamp);

    if(clamp_mask.any()) { // hopefully rare
        value.y() = ternary(clamp_mask, Float4(), value.y());  // both cases set derivative to 0

        auto outer = Float4(1.f/6.f);
        auto inner = Float4(2.f/3.f);
        
        Float4 c0(bspline_coeff[0], Alignment::unaligned);
        Float4 c1(bspline_coeff[1], Alignment::unaligned);
        Float4 c2(bspline_coeff[2], Alignment::unaligned);
        Float4 c3(bspline_coeff[3], Alignment::unaligned);
        transpose4(c0,c1,c2,c3);
        auto left_clamp = outer*c0 + inner*c1 + outer*c2;

        value.x() = ternary(too_small, left_clamp, value.x());

        Float4 cn4(bspline_coeff[0]+n_knot-4, Alignment::unaligned);
        Float4 cn3(bspline_coeff[1]+n_knot-4, Alignment::unaligned);
        Float4 cn2(bspline_coeff[2]+n_knot-4, Alignment::unaligned);
        Float4 cn1(bspline_coeff[3]+n_knot-4, Alignment::unaligned);
        transpose4(cn4,cn3,cn2,cn1);
        auto right_clamp = outer*cn3 + inner*cn2 + outer*cn1;

        value.x() = ternary(too_big,  right_clamp, value.x());
    }
    return value;
}

//! \brief Coefficient derivative for splines in the B-spline representation
//!
//! The derivative of a spline has 4 non-zero coefficients in the B-spline basis,
//! which are the 4 coefficients that contribute to that value.  This function
//! returns the value of those coefficients in result and the first coefficient with
//! non-zero derivative as starting_bin.
inline void deBoor_coeff_deriv(int* starting_bin, float result[4], const float x) {
    // this function is not intended to be especially efficient

    int x_bin = int(x); // must be at least 1
    *starting_bin = x_bin-1;
    float y = x-x_bin + 1.f; // ensure y in [1.,2)

    float dc[4];

    // derivative with respect to coefficient
    // is the value of spline with zeros for every coefficient
    // except that one

    for(int i=0; i<4; ++i) {
        dc[0]=dc[1]=dc[2]=dc[3]=0.f;
        dc[i]=1.f;
        result[i] = deBoor_value_and_deriv(dc, y).x();
    }
}

//! \brief Coefficient derivative for clamped splines in the B-spline representation
//!
//! The derivative of a spline has 4 non-zero coefficients in the B-spline basis,
//! which are the 4 coefficients that contribute to that value.  This function
//! returns the value of those coefficients in result and the first coefficient with
//! non-zero derivative as starting_bin.
inline void clamped_deBoor_coeff_deriv(int* starting_bin,
        float result[4], const float x, int n_knot) {
    if(x<=1.f) {
        *starting_bin = 0;
        result[0] = 1.f/6.f;
        result[1] = 2.f/3.f;
        result[2] = 1.f/6.f;
        result[3] = 0.f;
    } else if(x>=n_knot-2) {
        *starting_bin = n_knot-4;
        result[0] = 0.f;
        result[1] = 1.f/6.f;
        result[2] = 2.f/3.f;
        result[3] = 1.f/6.f;
    } else {
        deBoor_coeff_deriv(starting_bin, result, x);
    }
}
#endif

//! \brief One evaluation of the B-spline at x, as deBoor_value_and_deriv(const float* [4], Float4) evaluates each lane
UPSIDE_HD inline Vec<2> deBoor_lane(const float* bspline_coeff, float x) {
    int x_bin = int(x);  // must be at least 1
    float y = x - truncf(x);
    const float* c = bspline_coeff - 1 + x_bin;
    return uniform_deBoor_algorithm(c[0], c[1], c[2], c[3], y);
}

//! \brief One evaluation of the B-spline at x, reading only the coefficients the table has
//!
//! `deBoor_lane` takes its bin from the integer part of x, so at the very top of a table's domain
//! (x = n_knot-2 exactly, which a cosine of +1 reaches) it reads one coefficient past the end.  The
//! fourth weight there is zero, so on a table with something after it the value is right and the read is
//! only wrong; on the last table of a parameter block it is a read past the allocation.
//!
//! Holding the bin at the last one and carrying the position within it to 1 is the same cubic on four
//! coefficients that exist: at a bin's right end the basis is (0, 1, 4, 1)/6, which is what the next bin
//! gives at its left end, and the slope is likewise unchanged.  Below the top the bin is the same one
//! `deBoor_lane` picks and the arithmetic is identical.
UPSIDE_HD inline Vec<2> bounded_deBoor_lane(const float* bspline_coeff, float x, int n_knot) {
    int x_bin = int(x);  // must be at least 1
    if(n_knot-3 < x_bin) x_bin = n_knot-3;
    const float* c = bspline_coeff - 1 + x_bin;
    return uniform_deBoor_algorithm(c[0], c[1], c[2], c[3], x - x_bin);
}

//! \brief The derivative with respect to each of the four coefficients `bounded_deBoor_lane` reads, and
//! the first of their indices
//!
//! `deBoor_coeff_deriv` carries the same off-the-end bin as `deBoor_lane`, and there it is a *write* past
//! the end of the derivative vector rather than a read.  The bin is held back the same way, which moves
//! the four weights onto the four coefficients the value was built from.
inline void bounded_deBoor_coeff_deriv(int* starting_bin, float result[4], float x, int n_knot) {
    int x_bin = int(x);
    if(n_knot-3 < x_bin) x_bin = n_knot-3;
    *starting_bin = x_bin-1;
    float y = x - x_bin + 1.f;  // in [1, 2], the position in a bin of a table of four coefficients

    float dc[4];
    for(int i=0; i<4; ++i) {
        dc[0]=dc[1]=dc[2]=dc[3]=0.f;
        dc[i]=1.f;
        result[i] = bounded_deBoor_lane(dc, y, 4).x();
    }
}

//! \brief One evaluation of the clamped B-spline at x, as clamped_deBoor_value_and_deriv(const float* [4], Float4,
//! int) evaluates each lane
UPSIDE_HD inline Vec<2> clamped_deBoor_lane(const float* bspline_coeff, float x, int n_knot) {
    bool too_small = x<1.f;
    bool too_big   = float(n_knot-2)<=x;
    auto value = deBoor_lane(bspline_coeff, (too_small || too_big) ? 1.f : x);
    if(too_small || too_big) {
        value.y() = 0.f;
        float outer = 1.f/6.f, inner = 2.f/3.f;
        const float* c = bspline_coeff;
        if(too_small) value.x() = outer*c[0] + inner*c[1] + outer*c[2];
        if(too_big)   value.x() = outer*c[n_knot-3] + inner*c[n_knot-2] + outer*c[n_knot-1];
    }
    return value;
}


//! \brief Old-style spline object -- not intended for new code
template<int NDIM_VALUE>
struct LayeredPeriodicSpline2D {
    const int n_layer;
    const int nx;
    const int ny;
    std::vector<float> coefficients;

    LayeredPeriodicSpline2D(int n_layer_, int nx_, int ny_):
        n_layer(n_layer_), nx(nx_), ny(ny_), coefficients(n_layer*nx*ny*NDIM_VALUE*16)
    {}

    void fit_spline(const double* data) // size (n_layer, nx, ny, NDIM_VALUE)
    {
        // store values in float, but solve system in double
        std::vector<double> coeff_tmp(nx*ny*16);
        std::vector<double> data_tmp(nx*ny);
        std::vector<double> temp_storage((nx+8)*(ny+8)*4);

        for(int il=0; il<n_layer; ++il) {
            for(int id=0; id<NDIM_VALUE; ++id) {

                // copy data to buffer to solve spline
                for(int ix=0; ix<nx; ++ix) 
                    for(int iy=0; iy<ny; ++iy) 
                        data_tmp[ix*ny+iy] = data[((il*nx + ix)*ny + iy)*NDIM_VALUE + id];

                solve_periodic_2d_spline(nx,ny, coeff_tmp.data(), data_tmp.data(), temp_storage.data());

                // copy spline coefficients to coefficient array
                for(int ix=0; ix<nx; ++ix) 
                    for(int iy=0; iy<ny; ++iy) 
                        for(int ic=0; ic<16; ++ic) 
                            coefficients[(((il*nx+ix)*ny+iy)*NDIM_VALUE+id)*16+ic] = coeff_tmp[(ix*ny+iy)*16+ic];
            }
        }
    }


    void evaluate_value_and_deriv(
            float* restrict value, 
            float* restrict dx, 
            float* restrict dy, 
            int layer, float x, float y) const {
        // order of answer is (dx1,dy1,value1, dx2,dy2,value2, ...)
        int x_bin = int(x);
        int y_bin = int(y);

        float fx = x - x_bin;
        float fy = y - y_bin;

        const float* c = coefficients.data() + (layer*nx*ny + x_bin*ny + y_bin)*16*NDIM_VALUE;

        for(int id=0; id<NDIM_VALUE; ++id) 
            spline_value_and_deriv(value[id], dx[id], dy[id], c+id*16, fx, fy);
    }
};


//! \brief LayeredClampedSpline1D::evaluate_value_and_deriv on the spline's arrays
template<int NDIM_VALUE>
UPSIDE_HD inline void clamped_spline_value_and_deriv(float* restrict result, const float* coefficients,
        const float* left_clamped_value, const float* right_clamped_value, int nx, int layer, float x) {
    if(x>=nx-1) {
        for(int id=0; id<NDIM_VALUE; ++id) {
            result[id*2+0] = 0.f;
            result[id*2+1] = right_clamped_value[layer*NDIM_VALUE+id];
        }
    } else if(x<=0) {
        for(int id=0; id<NDIM_VALUE; ++id) {
            result[id*2+0] = 0.f;
            result[id*2+1] = left_clamped_value[layer*NDIM_VALUE+id];
        }
    } else {
        int x_bin = int(x);
        float fx = x - x_bin;

        const float* c = coefficients + (layer*(nx-1) + x_bin)*4*NDIM_VALUE;
        for(int id=0; id<NDIM_VALUE; ++id)
            spline_value_and_deriv(result+id*2, c+id*4, fx);
    }
}

//! \brief Old-style spline object -- not intended for new code
template<int NDIM_VALUE>
struct LayeredClampedSpline1D {
    const int n_layer;
    const int nx;
    std::vector<float> coefficients;
    std::vector<float> left_clamped_value;
    std::vector<float> right_clamped_value;

    LayeredClampedSpline1D(int n_layer_, int nx_):
        n_layer(n_layer_), nx(nx_), coefficients(n_layer*nx*NDIM_VALUE*4),
        left_clamped_value (n_layer*NDIM_VALUE),
        right_clamped_value(n_layer*NDIM_VALUE)
    {}

    void fit_spline(const double* data,                 // size (n_layer, nx, NDIM_VALUE)
                    const double* end_slope = nullptr)  // size (n_layer, NDIM_VALUE, 2), derivative at x = 0 and nx-1; zero if null
    {
        // store values in float, but solve system in double
        std::vector<double> coeff_tmp((nx-1)*4);
        std::vector<double> data_tmp(nx);
        std::vector<double> temp_storage(4*nx);

        for(int il=0; il<n_layer; ++il) {
            for(int id=0; id<NDIM_VALUE; ++id) {
                left_clamped_value [il*NDIM_VALUE+id] = data[(il*nx + 0     )*NDIM_VALUE + id];
                right_clamped_value[il*NDIM_VALUE+id] = data[(il*nx + (nx-1))*NDIM_VALUE + id];

                // copy data to buffer to solve spline
                for(int ix=0; ix<nx; ++ix) 
                    data_tmp[ix] = data[(il*nx + ix)*NDIM_VALUE + id];

                double left_slope  = end_slope ? end_slope[(il*NDIM_VALUE + id)*2 + 0] : 0.;
                double right_slope = end_slope ? end_slope[(il*NDIM_VALUE + id)*2 + 1] : 0.;
                solve_clamped_1d_spline(nx, coeff_tmp.data(), data_tmp.data(), left_slope, right_slope, temp_storage.data());

                // copy spline coefficients to coefficient array
                for(int ix=0; ix<nx-1; ++ix)   // nx-1 splines in clamped spline
                    for(int ic=0; ic<4; ++ic) 
                        coefficients[((il*(nx-1)+ix)*NDIM_VALUE+id)*4+ic] = coeff_tmp[ix*4+ic];
            }
        }
    }
        
    // result contains (dx1, value1, dx2, value2, ...)
    void evaluate_value_and_deriv(float* restrict result, int layer, float x) const {
        clamped_spline_value_and_deriv<NDIM_VALUE>(result, coefficients.data(), left_clamped_value.data(),
                right_clamped_value.data(), nx, layer, x);
    }
};
#endif
