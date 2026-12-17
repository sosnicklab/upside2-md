#include "deriv_engine.h"
#include <string>
#include "affine.h"
#include <cmath>
#include "h5_support.h"
#include <vector>
#include "spline.h"
#include <iostream>

#define N_AMINO_ACID_TYPE 20

using namespace h5;
using namespace std;

struct MembraneCBPotential : public PotentialNode
{
    int n_elem;        // number of residues to process
    int n_restype;

    vector<int> cb_index;
    vector<int> res_type;

    CoordNode& res_pos;  // CB atom
    CoordNode& environment_coverage;
    CoordNode& center_of_curvature;
    vector<float> weights;

    int n_bl;
    vector<float> bl_nodes;
    float bl_range_sharpness;
    float left_right_node;
    float left_right_sharpness;

    bool  use_curvature;
    float curvature_sign;

    int n_node;
    float zstart;
    float zscale;

    vector<float> coeff;      // length n_restype*n_coeff

    MembraneCBPotential(hid_t grp, CoordNode& res_pos_,
                                   CoordNode& environment_coverage_,
                                   CoordNode& centre_of_curvature_ ):
        PotentialNode(),
        n_elem              (get_dset_size(1, grp, "cb_index")[0]),
        n_restype           (get_dset_size(3, grp, "coeff")[0]),
        cb_index            (n_elem),
        res_type            (n_elem),
        res_pos             (res_pos_),
        environment_coverage(environment_coverage_),
        center_of_curvature (centre_of_curvature_),
        weights             (get_dset_size(1, grp, "weights")[0]),
        n_bl                (get_dset_size(3, grp, "coeff")[1]),
        bl_nodes            (n_bl-1),
        bl_range_sharpness  (read_attribute<float>(grp, ".", "bl_range_sharpness" )),
        left_right_node     (read_attribute<float>(grp, ".", "left_right_node" )),
        left_right_sharpness(read_attribute<float>(grp, ".", "left_right_sharpness" )),
        use_curvature       (read_attribute<int>  (grp, ".", "use_curvature" )),
        curvature_sign      (read_attribute<float>(grp, ".", "curvature_sign" )),
        n_node              (get_dset_size(3, grp, "coeff")[2]),
        zstart              (read_attribute<float>(grp, ".", "z_start" )),
        zscale              (read_attribute<float>(grp, ".", "z_scale" )),
        coeff               (n_restype*n_bl*n_node)
    {
        check_elem_width_lower_bound(res_pos, 3);
        check_elem_width_lower_bound(environment_coverage, 1);

        check_size(grp, "res_type", n_elem);
        check_size(grp, "bl_nodes", n_bl-1);
        check_size(grp, "coeff",    n_restype, n_bl, n_node);

        traverse_dset<1, int>  (grp, "cb_index",  [&](size_t n, int x) {
                if(x<0 || x>=res_pos.n_elem || (x+1)*n_restype>environment_coverage.n_elem)
                    throw string("cb_membrane_potential cb_index outside its CB or environment_coverage input");
                cb_index[n] = x;});
        traverse_dset<1, int>  (grp, "res_type",  [&](size_t n, int x) {
                if(x<0 || x>=n_restype) throw string("cb_membrane_potential res_type outside coeff");
                res_type[n] = x;});
        traverse_dset<1, float>(grp, "weights",   [&](size_t n, float x) {weights[n]  = x;});
        if(int(weights.size()) < n_restype) throw string("cb_membrane_potential needs one weight per residue type");
        traverse_dset<1, float>(grp, "bl_nodes",  [&](size_t n, float x) {bl_nodes[n] = x;});

        traverse_dset<3, float>(grp, "coeff",[&](size_t n, size_t l, size_t c, float x) 
                        { coeff[n*n_node*n_bl + l*n_node + c] = x;} );
    }

    virtual void compute_value(ComputeMode mode) {
        VecArray cb_pos       = res_pos.output;
        VecArray cb_pos_sens  = res_pos.sens;
        VecArray env_cov      = environment_coverage.output;
        VecArray env_cov_sens = environment_coverage.sens;

        potential = 0.f;

        vector<float> bl_score1(n_bl-1);
        vector<float> bl_score2(n_bl-1);
        vector<float> d_bl_score1(n_bl-1);
        vector<float> d_bl_score2(n_bl-1);
        vector<float> bl_score(n_bl);
        vector<float> d_bl_score(n_bl);


        auto ccenter = load_vec<3>(center_of_curvature.output, 0);
        float curvature_radius = ccenter.z()*-1.f*curvature_sign;

        for(int nr=0; nr<n_elem; ++nr) {
            int rt = res_type[nr];
            int ri = cb_index[nr];
        
            // burial level
            float bl = 0.0;
            for(int aa: range(n_restype)) 
                bl += weights[aa] * env_cov(0, ri*n_restype+aa);

            for (int i: range(n_bl-1)) {
                auto s1 = compact_sigmoid(bl-bl_nodes[i], bl_range_sharpness);
                auto s2 = compact_sigmoid(bl_nodes[i]-bl, bl_range_sharpness);
                bl_score1[i]   = s1.x();
                d_bl_score1[i] = s1.y();
                bl_score2[i]   = s2.x();
                d_bl_score2[i] = -s2.y();
            }

            bl_score[0]   = bl_score1[0];
            d_bl_score[0] = d_bl_score1[0];
            bl_score[n_bl-1]   = bl_score2[n_bl-2];
            d_bl_score[n_bl-1] = d_bl_score2[n_bl-2];
            for (int i: range(n_bl-2)) {
                bl_score[i+1]   = bl_score2[i]*bl_score1[i+1];
                d_bl_score[i+1] = d_bl_score2[i]*bl_score1[i+1] + bl_score2[i]*d_bl_score1[i+1];
            }

            // z
            float cb_z = cb_pos(2, ri);
            float dist = 0.f;
            float r_dist = 1.f;
            auto xyz = load_vec<3>(cb_pos, ri) - ccenter;   // from the centre of curvature

            if (use_curvature) {
                dist = mag( xyz );
                r_dist = 1.f/dist;
                cb_z = curvature_sign* ( dist - curvature_radius );
            }

            auto sig_left = compact_sigmoid(cb_z-left_right_node, left_right_sharpness);
            float ll  = sig_left.x();
            float lr  = 1.f-sig_left.x();
            float dll = sig_left.y();
            float dlr = -sig_left.y();

            auto coord_left  = ( cb_z-zstart)*zscale;
            auto coord_right = (-cb_z-zstart)*zscale;

            float df_dx  = 0.0;
            float df_dy  = 0.0;
            float df_dz  = 0.0;
            float df_dbl = 0.0;
            for (int i: range(n_bl)) {
                int shift = (rt*n_bl + i)*n_node;
                auto v = clamped_deBoor_value_and_deriv(coeff.data() + shift, coord_left, n_node);
                float f_left  = v.x();
                float df_left = v.y()*zscale;

                v = clamped_deBoor_value_and_deriv(coeff.data() + shift, coord_right, n_node);
                float f_right  = v.x();
                float df_right = -v.y()*zscale;

                float fs  = ll*f_left + lr*f_right;
                float dfs = ll*df_left + dll*f_left + lr*df_right + dlr*f_right;

                potential +=   bl_score[i] *  fs;
                df_dbl    += d_bl_score[i] *  fs;
                if (use_curvature) {
                    float sen_d = curvature_sign * bl_score[i] * dfs * r_dist; 
                    df_dx += sen_d * xyz.x();
                    df_dy += sen_d * xyz.y();
                    df_dz += sen_d * xyz.z();
                }
                else
                    df_dz += bl_score[i] * dfs;
            }

            if (use_curvature) {
                cb_pos_sens (0, ri)  += df_dx;
                cb_pos_sens (1, ri)  += df_dy;
            }
            cb_pos_sens (2, ri)  += df_dz;
            for(int aa: range(n_restype)) 
                env_cov_sens(0, ri*n_restype+aa) += weights[aa] * df_dbl;
        }
    }

    virtual std::vector<float> get_param() const override {
        int np = n_restype*n_bl*n_node;
        vector<float> params(np, 0.f);
        for(int n=0;n<np;n++) {
            params[n] = coeff[n];
        }
        return params;
    }

    virtual void set_param(const std::vector<float>& new_params) override {
        int np = n_restype*n_bl*n_node;
        for(int n=0;n<np;n++) {
            coeff[n] = new_params[n];
        }
    }

#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {
        int np = n_restype*n_bl*n_node;
        vector<float> deriv(np, 0.f);

        VecArray cb_pos  = res_pos.output;
        VecArray env_cov = environment_coverage.output;

        vector<float> bl_score1(n_bl-1);
        vector<float> bl_score2(n_bl-1);
        vector<float> d_bl_score1(n_bl-1);
        vector<float> d_bl_score2(n_bl-1);
        vector<float> bl_score(n_bl);
        vector<float> d_bl_score(n_bl);

        auto ccenter = load_vec<3>(center_of_curvature.output, 0);
        float curvature_radius = ccenter.z()*-1.f*curvature_sign;

        for(int nr=0; nr<n_elem; ++nr) {
            int rt = res_type[nr];
            int ri = cb_index[nr];

            float bl = 0.0;
            for(int aa: range(n_restype)) 
                bl += weights[aa] * env_cov(0, ri*n_restype+aa);
            for (int i: range(n_bl-1)) {
                auto s1 = compact_sigmoid(bl-bl_nodes[i], bl_range_sharpness);
                auto s2 = compact_sigmoid(bl_nodes[i]-bl, bl_range_sharpness);
                bl_score1[i]   = s1.x();
                bl_score2[i]   = s2.x();
            }
            bl_score[0]       = bl_score1[0];
            for (int i: range(n_bl-2)) 
                bl_score[i+1] = bl_score2[i]*bl_score1[i+1];
            bl_score[n_bl-1]  = bl_score2[n_bl-2];

            float cb_z        = cb_pos(2, ri);
            if (use_curvature) {
                auto xyz = load_vec<3>(cb_pos, ri);
                float dist = mag( xyz - ccenter );
                cb_z = curvature_sign* ( dist - curvature_radius );
            }
            auto  sig_left    = compact_sigmoid(cb_z-left_right_node, left_right_sharpness);
            float ll          = sig_left.x();
            float lr          = 1.f-sig_left.x();

            auto  coord_left  = ( cb_z-zstart)*zscale;
            auto  coord_right = (-cb_z-zstart)*zscale;

            int starting_bin;
            float result[4];
            clamped_deBoor_coeff_deriv(&starting_bin, result, coord_left, n_node);
            for (int bi: range(n_bl)) {
                int shift = (rt*n_bl + bi)*n_node;
                for(int i: range(4)) deriv[shift+starting_bin+i] += result[i]*bl_score[bi]*ll;
            }

            clamped_deBoor_coeff_deriv(&starting_bin, result, coord_right, n_node);
            for (int bi: range(n_bl)) {
                int shift = (rt*n_bl + bi)*n_node;
                for(int i: range(4)) deriv[shift+starting_bin+i] += result[i]*bl_score[bi]*lr;
            }
        }
        return deriv;
    }
#endif
};

static RegisterNodeType<MembraneCBPotential, 3> membrane_cb_potential_node("cb_membrane_potential");

struct MembraneHBPotential : public PotentialNode
{
    int n_elem;        // number of residues to process

    vector<int> hb_index;
    vector<int> hb_type;

    CoordNode& protein_hbond;
    CoordNode& center_of_curvature;

    int   n_node;
    float zstart;
    float zscale;
    float left_right_node;
    float left_right_sharpness;

    bool  use_curvature;
    float curvature_sign;

    vector<float> coeff;      // length n_restype*n_coeff

    MembraneHBPotential(hid_t grp, CoordNode& protein_hbond_, CoordNode& center_of_curvature_):
        PotentialNode(),
        n_elem              (get_dset_size(1, grp, "hb_index")[0]),
        hb_index            (n_elem),
        hb_type             (n_elem),
        protein_hbond       (protein_hbond_),
        center_of_curvature (center_of_curvature_),
        n_node              (get_dset_size(3, grp, "coeff")[2]),
        zstart              (read_attribute<float>(grp, ".", "z_start" )),
        zscale              (read_attribute<float>(grp, ".", "z_scale" )),
        left_right_node     (read_attribute<float>(grp, ".", "left_right_node" )),
        left_right_sharpness(read_attribute<float>(grp, ".", "left_right_sharpness" )),
        use_curvature       (read_attribute<int>  (grp, ".", "use_curvature" )),
        curvature_sign      (read_attribute<float>(grp, ".", "curvature_sign" )),
        coeff               (2*2*n_node)
    {
        check_elem_width_lower_bound(protein_hbond, 7);
        check_size(grp, "hb_type",  n_elem);
        check_size(grp, "coeff",  2, 2, n_node);
        traverse_dset<1, int>  ( grp, "hb_index", [&](size_t n, int x) {
                if(x<0 || x>=protein_hbond.n_elem) throw string("hb_membrane_potential hb_index outside protein_hbond");
                hb_index[n] = x;} );
        traverse_dset<1, int>  ( grp, "hb_type",  [&](size_t n, int x) {
                if(x<0 || x>1) throw string("hb_membrane_potential hb_type must be 0 (donor) or 1 (acceptor)");
                hb_type[n]  = x;} );

        traverse_dset<3, float>(grp, "coeff",[&](size_t n, size_t l, size_t c, float x) 
                        { coeff[(n*2+l)*n_node + c] = x;} );
    }

    virtual void compute_value(ComputeMode mode) {
        VecArray hb_pos  = protein_hbond.output;
        VecArray hb_sens = protein_hbond.sens;

        potential = 0.f;

        auto ccenter = load_vec<3>(center_of_curvature.output, 0);
        float curvature_radius = ccenter.z()*-1.f*curvature_sign;

        for(int nv=0; nv<n_elem; ++nv) {

            int   rt          = hb_type[nv];
            int   ri          = hb_index[nv];
            float hb_z        = hb_pos(2, ri);
            float hb_prob     = hb_pos(6, ri);  // probability that his virtual participates in any HBond

            float dist = 0.f;
            float r_dist = 1.f;
            auto xyz = load_vec<3>(hb_pos, ri) - ccenter;   // from the centre of curvature
            if (use_curvature) {
                dist = mag( xyz );
                r_dist = 1.f/dist;
                hb_z = curvature_sign* ( dist - curvature_radius );
            }

            auto  coord_left  = ( hb_z-zstart)*zscale;
            auto  coord_right = (-hb_z-zstart)*zscale;
        
            auto sig_left = compact_sigmoid(hb_z-left_right_node, left_right_sharpness);
            float ll      = sig_left.x();
            float lr      = 1.f-sig_left.x();
            float dll     = sig_left.y();
            float dlr     = -sig_left.y();

            auto f1l   = clamped_deBoor_value_and_deriv(coeff.data() + (rt*2)*n_node, coord_left,  n_node);
            auto f1r   = clamped_deBoor_value_and_deriv(coeff.data() + (rt*2)*n_node, coord_right, n_node);
            float fs1  = ll*f1l.x() + lr*f1r.x();
            float dfs1 = ll*f1l.y()*zscale + dll*f1l.x() - lr*f1r.y()*zscale + dlr*f1r.x();

            float uhb_prob      = 1.f-hb_prob;
            float sqr_uhb_prob  = sqr(uhb_prob);
            potential          += sqr_uhb_prob  *  fs1;
            hb_sens(6, ri)     += -2.f*uhb_prob *  fs1;


            auto f2l   = clamped_deBoor_value_and_deriv(coeff.data() + (rt*2+1)*n_node, coord_left,  n_node);
            auto f2r   = clamped_deBoor_value_and_deriv(coeff.data() + (rt*2+1)*n_node, coord_right, n_node);
            float fs2  = ll*f2l.x() + lr*f2r.x();
            float dfs2 = ll*f2l.y()*zscale + dll*f2l.x() - lr*f2r.y()*zscale + dlr*f2r.x();

            float sqr_hb_prob   = 1.f - sqr(1.f-hb_prob);
            potential          += sqr_hb_prob *  fs2;
            hb_sens(6, ri)     += 2.f*uhb_prob *  fs2;

            if (use_curvature) {
                float sen_d = curvature_sign * sqr_uhb_prob  * dfs1 * r_dist; 
                hb_sens(0, ri) += sen_d * xyz.x();
                hb_sens(1, ri) += sen_d * xyz.y();
                hb_sens(2, ri) += sen_d * xyz.z();
                sen_d = curvature_sign * sqr_hb_prob  * dfs2 * r_dist; 
                hb_sens(0, ri) += sen_d * xyz.x();
                hb_sens(1, ri) += sen_d * xyz.y();
                hb_sens(2, ri) += sen_d * xyz.z();
            }
            else {
                hb_sens(2, ri) += sqr_uhb_prob  * dfs1;
                hb_sens(2, ri) += sqr_hb_prob * dfs2;
            }
        }
    }

    virtual std::vector<float> get_param() const override {
        int np = 2*2*n_node;
        vector<float> params(np, 0.f);
        for(int n=0;n<np;n++) {
            params[n] = coeff[n];
        }
        return params;
    }

    virtual void set_param(const std::vector<float>& new_params) override {
        int np = 2*2*n_node;
        for(int n=0;n<np;n++) {
            coeff[n]  = new_params[n];
        }
    }

#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {
        int np = 2*2*n_node;
        vector<float> deriv(np, 0.f);
        VecArray hb_pos = protein_hbond.output;

        auto ccenter = load_vec<3>(center_of_curvature.output, 0);
        float curvature_radius = ccenter.z()*-1.f*curvature_sign;

        for(int nv=0; nv<n_elem; ++nv) {

            int   rt           = hb_type[nv];
            int   ri           = hb_index[nv];

            float hb_z         = hb_pos(2, ri);
            if (use_curvature) {
                auto xyz = load_vec<3>(hb_pos, ri);
                float dist = mag( xyz - ccenter );
                hb_z = curvature_sign* ( dist - curvature_radius );
            }

            auto  coord_left   = ( hb_z-zstart)*zscale;
            auto  coord_right  = (-hb_z-zstart)*zscale;
            auto  sig_left     = compact_sigmoid(hb_z-left_right_node, left_right_sharpness);
            float ll           = sig_left.x();
            float lr           = 1.f-sig_left.x();

            float hb_prob      = hb_pos(6, ri);  // probability that his virtual participates in any HBond
            float uhb_prob     = 1.f-hb_prob;
            float sqr_uhb_prob = sqr(uhb_prob);
            float sqr_hb_prob  = 1.f - sqr_uhb_prob;

            int starting_bin;
            float result[4];
            clamped_deBoor_coeff_deriv(&starting_bin, result, coord_left, n_node);
            for(int i: range(4)) deriv[(rt*2+0)*n_node+starting_bin+i] += result[i]*ll*sqr_uhb_prob;
            for(int i: range(4)) deriv[(rt*2+1)*n_node+starting_bin+i] += result[i]*ll*sqr_hb_prob;

            clamped_deBoor_coeff_deriv(&starting_bin, result, coord_right, n_node);
            for(int i: range(4)) deriv[(rt*2+0)*n_node+starting_bin+i] += result[i]*lr*sqr_uhb_prob;
            for(int i: range(4)) deriv[(rt*2+1)*n_node+starting_bin+i] += result[i]*lr*sqr_hb_prob;
        }
        return deriv;
    }
#endif
};

static RegisterNodeType<MembraneHBPotential, 2> membrane_hb_potential_node("hb_membrane_potential");

// The channel membrane potential of a CB (Peng's channel model): in each burial bin, the lipid-facing table coeff and
// the residue type's inner table coeff_inner, mixed by
//     surfv = slab S + (1-slab) [bin > 0],
//     E = sum_bl bl_score[bl] (surfv f(coeff[rt,bl], z) + (1-surfv) f(coeff_inner[rt], z)),
// S the residue's lipid-facing score (the surface node) and slab = compact_sigmoid(|z| - half_thickness,
// switch_sharpness): inside the slab every bin mixes by S; outside it bin 0 runs on the inner table and the others on
// their lipid-facing tables.  Both factors are smooth, so the force carries every change of the energy.
struct MembraneSurfCBPotential : public PotentialNode
{
    int n_elem;        // number of residues to process
    int n_restype;

    vector<int> cb_index;
    vector<int> res_type;

    CoordNode& res_pos;  // CB atom
    CoordNode& environment_coverage;
    CoordNode& surface;

    vector<float> weights;

    int n_bl;
    vector<float> bl_nodes;
    float bl_range_sharpness;
    float left_right_node;
    float left_right_sharpness;

    int n_node;
    float zstart;
    float zscale;
    float half_thickness;
    float switch_sharpness;

    vector<float> coeff;
    vector<float> coeff_inner;

    MembraneSurfCBPotential(hid_t grp, CoordNode& res_pos_,
                                       CoordNode& environment_coverage_,
                                       CoordNode& surface_):
        PotentialNode(),
        n_elem               (get_dset_size(1, grp, "cb_index")[0]),
        n_restype            (get_dset_size(3, grp, "coeff")[0]),
        cb_index             (n_elem),
        res_type             (n_elem),
        res_pos              (res_pos_),
        environment_coverage (environment_coverage_),
        surface              (surface_),
        weights              (get_dset_size(1, grp, "weights")[0]),
        n_bl                 (get_dset_size(3, grp, "coeff")[1]),
        bl_nodes             (n_bl-1),
        bl_range_sharpness   (read_attribute<float>(grp, ".", "bl_range_sharpness" )),
        left_right_node      (read_attribute<float>(grp, ".", "left_right_node" )),
        left_right_sharpness (read_attribute<float>(grp, ".", "left_right_sharpness" )),
        n_node               (get_dset_size(3, grp, "coeff")[2]),
        zstart               (read_attribute<float>(grp, ".", "z_start" )),
        zscale               (read_attribute<float>(grp, ".", "z_scale" )),
        half_thickness       (read_attribute<float>(grp, ".", "half_thickness" )),
        switch_sharpness     (read_attribute<float>(grp, ".", "switch_sharpness" )),
        coeff                (n_restype*n_bl*n_node),
        coeff_inner          (n_restype*n_node)
    {
        check_elem_width_lower_bound(res_pos, 3);
        check_elem_width_lower_bound(environment_coverage, 1);

        check_size(grp, "res_type",    n_elem);
        check_size(grp, "bl_nodes",    n_bl-1);
        check_size(grp, "coeff",       n_restype, n_bl, n_node);
        check_size(grp, "coeff_inner", n_restype, n_node);
        if(!(switch_sharpness > 0.f) || half_thickness*switch_sharpness <= 1.f)
            throw string("cb_surf_membrane_potential needs switch_sharpness > 0 and half_thickness above "
                         "1/switch_sharpness, so that the slab weight is 1 at the bilayer centre");

        traverse_dset<1, int>  (grp, "cb_index", [&](size_t n, int x) {
                if(x<0 || x>=res_pos.n_elem || x>=surface.n_elem || (x+1)*n_restype>environment_coverage.n_elem)
                    throw string("cb_surf_membrane_potential cb_index outside its CB, environment_coverage or surface input");
                cb_index[n] = x;});
        traverse_dset<1, int>  (grp, "res_type", [&](size_t n, int x) {
                if(x<0 || x>=n_restype) throw string("cb_surf_membrane_potential res_type outside coeff");
                res_type[n] = x;});
        traverse_dset<1, float>(grp, "weights",  [&](size_t n, float x) {weights[n]  = x;});
        if(int(weights.size()) < n_restype) throw string("cb_surf_membrane_potential needs one weight per residue type");
        traverse_dset<1, float>(grp, "bl_nodes", [&](size_t n, float x) {bl_nodes[n] = x;});

        traverse_dset<3, float>(grp, "coeff",    [&](size_t n, size_t l, size_t c, float x)
                        { coeff[n*n_node*n_bl + l*n_node + c] = x;} );

        traverse_dset<2, float>(grp, "coeff_inner", [&](size_t n, size_t c, float x)
                        { coeff_inner[n*n_node + c] = x;} );
    }

    virtual void compute_value(ComputeMode mode) {
        VecArray cb_pos       = res_pos.output;
        VecArray cb_pos_sens  = res_pos.sens;
        VecArray env_cov      = environment_coverage.output;
        VecArray env_cov_sens = environment_coverage.sens;
        VecArray surf         = surface.output;
        VecArray surf_sens    = surface.sens;

        potential = 0.f;

        vector<float> bl_score1(n_bl-1);
        vector<float> bl_score2(n_bl-1);
        vector<float> d_bl_score1(n_bl-1);
        vector<float> d_bl_score2(n_bl-1);
        vector<float> bl_score(n_bl);
        vector<float> d_bl_score(n_bl);

        for(int nr=0; nr<n_elem; ++nr) {
            int rt = res_type[nr];
            int ri = cb_index[nr];

            // burial level
            float bl = 0.0;
            for(int aa: range(n_restype))
                bl += weights[aa] * env_cov(0, ri*n_restype+aa);

            for (int i: range(n_bl-1)) {
                auto s1 = compact_sigmoid(bl-bl_nodes[i], bl_range_sharpness);
                auto s2 = compact_sigmoid(bl_nodes[i]-bl, bl_range_sharpness);
                bl_score1[i]   = s1.x();
                d_bl_score1[i] = s1.y();
                bl_score2[i]   = s2.x();
                d_bl_score2[i] = -s2.y();
            }

            bl_score[0]        = bl_score1[0];
            d_bl_score[0]      = d_bl_score1[0];
            bl_score[n_bl-1]   = bl_score2[n_bl-2];
            d_bl_score[n_bl-1] = d_bl_score2[n_bl-2];
            for (int i: range(n_bl-2)) {
                bl_score[i+1]   = bl_score2[i]*bl_score1[i+1];
                d_bl_score[i+1] = d_bl_score2[i]*bl_score1[i+1] + bl_score2[i]*d_bl_score1[i+1];
            }

            // z
            float cb_z = cb_pos(2, ri);

            auto sig_left = compact_sigmoid(cb_z-left_right_node, left_right_sharpness);
            float ll  = sig_left.x();
            float lr  = 1.f-sig_left.x();
            float dll = sig_left.y();
            float dlr = -sig_left.y();

            auto coord_left  = ( cb_z-zstart)*zscale;
            auto coord_right = (-cb_z-zstart)*zscale;

            auto  slab   = compact_sigmoid(fabsf(cb_z)-half_thickness, switch_sharpness);
            float d_slab = cb_z < 0.f ? -slab.y() : slab.y();
            float s      = surf(0, ri);

            auto  vi_l = clamped_deBoor_value_and_deriv(coeff_inner.data() + rt*n_node, coord_left,  n_node);
            auto  vi_r = clamped_deBoor_value_and_deriv(coeff_inner.data() + rt*n_node, coord_right, n_node);
            float fi   = ll*vi_l.x() + lr*vi_r.x();
            float dfi  = (ll*vi_l.y() - lr*vi_r.y())*zscale + dll*vi_l.x() + dlr*vi_r.x();

            float df_dz  = 0.f;
            float df_dbl = 0.f;
            float df_ds  = 0.f;

            for (int i: range(n_bl)) {
                float outside = i>0 ? 1.f : 0.f;
                float surfv   = slab.x()*s + (1.f-slab.x())*outside;

                int shift = (rt*n_bl + i)*n_node;
                auto  vo_l = clamped_deBoor_value_and_deriv(coeff.data() + shift, coord_left,  n_node);
                auto  vo_r = clamped_deBoor_value_and_deriv(coeff.data() + shift, coord_right, n_node);
                float fo   = ll*vo_l.x() + lr*vo_r.x();
                float dfo  = (ll*vo_l.y() - lr*vo_r.y())*zscale + dll*vo_l.x() + dlr*vo_r.x();

                float fs  = surfv*fo  + (1.f-surfv)*fi;
                float dfs = surfv*dfo + (1.f-surfv)*dfi + d_slab*(s-outside)*(fo-fi);

                potential += bl_score[i]   * fs;
                df_dbl    += d_bl_score[i] * fs;
                df_dz     += bl_score[i]   * dfs;
                df_ds     += bl_score[i]   * slab.x()*(fo-fi);
            }

            cb_pos_sens(2, ri) += df_dz;
            surf_sens  (0, ri) += df_ds;
            for(int aa: range(n_restype))
                env_cov_sens(0, ri*n_restype+aa) += weights[aa] * df_dbl;
        }
    }

    // parameters are coeff followed by coeff_inner
    virtual std::vector<float> get_param() const override {
        int np = n_restype*n_bl*n_node;
        int ni = n_restype*n_node;
        vector<float> params(np+ni, 0.f);
        for(int n=0;n<np;n++) params[n]    = coeff[n];
        for(int n=0;n<ni;n++) params[np+n] = coeff_inner[n];
        return params;
    }

    virtual void set_param(const std::vector<float>& new_params) override {
        int np = n_restype*n_bl*n_node;
        int ni = n_restype*n_node;
        if(int(new_params.size()) != np+ni)
            throw string("cb_surf_membrane_potential set_param: wrong number of parameters");
        for(int n=0;n<np;n++) coeff[n]       = new_params[n];
        for(int n=0;n<ni;n++) coeff_inner[n] = new_params[np+n];
    }

#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {
        int np = n_restype*n_bl*n_node;
        int ni = n_restype*n_node;
        vector<float> deriv(np+ni, 0.f);

        VecArray cb_pos  = res_pos.output;
        VecArray env_cov = environment_coverage.output;
        VecArray surf    = surface.output;

        vector<float> bl_score1(n_bl-1);
        vector<float> bl_score2(n_bl-1);
        vector<float> bl_score(n_bl);

        for(int nr=0; nr<n_elem; ++nr) {
            int rt = res_type[nr];
            int ri = cb_index[nr];

            float bl = 0.0;
            for(int aa: range(n_restype))
                bl += weights[aa] * env_cov(0, ri*n_restype+aa);
            for (int i: range(n_bl-1)) {
                bl_score1[i] = compact_sigmoid(bl-bl_nodes[i], bl_range_sharpness).x();
                bl_score2[i] = compact_sigmoid(bl_nodes[i]-bl, bl_range_sharpness).x();
            }
            bl_score[0]       = bl_score1[0];
            for (int i: range(n_bl-2))
                bl_score[i+1] = bl_score2[i]*bl_score1[i+1];
            bl_score[n_bl-1]  = bl_score2[n_bl-2];

            float cb_z  = cb_pos(2, ri);
            float slab  = compact_sigmoid(fabsf(cb_z)-half_thickness, switch_sharpness).x();
            float s     = surf(0, ri);

            float ll    = compact_sigmoid(cb_z-left_right_node, left_right_sharpness).x();
            float side[2]  = {ll, 1.f-ll};
            float coord[2] = {(cb_z-zstart)*zscale, (-cb_z-zstart)*zscale};

            int starting_bin;
            float result[4];
            for (int si: range(2)) {
                clamped_deBoor_coeff_deriv(&starting_bin, result, coord[si], n_node);
                for (int bi: range(n_bl)) {
                    float surfv = slab*s + (1.f-slab)*(bi>0 ? 1.f : 0.f);
                    int shift       = (rt*n_bl + bi)*n_node + starting_bin;
                    int shift_inner = np + rt*n_node + starting_bin;
                    for(int i: range(4)) deriv[shift+i]       += result[i]*bl_score[bi]*side[si]*surfv;
                    for(int i: range(4)) deriv[shift_inner+i] += result[i]*bl_score[bi]*side[si]*(1.f-surfv);
                }
            }
        }
        return deriv;
    }
#endif
};

static RegisterNodeType<MembraneSurfCBPotential, 3> membrane_surf_cb_potential_node("cb_surf_membrane_potential");

// The channel membrane potential of a backbone H or O (Peng's channel model): its unpaired and paired tables,
// lipid-facing (coeff) and inner (coeff_inner), mixed by outer = surfv cs(bl - 2.5, 2), the burial bl of its residue,
//     surfv = slab S + 1 - slab,    E = outer f(coeff[t], z, p) + (1-outer) f(coeff_inner[t], z, p),
// f = (1-p)^2 f_unpaired + (1-(1-p)^2) f_paired, p the H-bond probability, S and slab as for the CB: inside the slab
// the H or O mixes by S, outside it runs on the lipid-facing tables.
struct MembraneSurfHBPotential : public PotentialNode
{
    int n_elem;        // number of residues to process
    int n_restype;

    vector<int> hb_index;
    vector<int> hb_type;
    vector<int> hb_res;

    CoordNode& protein_hbond;
    CoordNode& environment_coverage;
    CoordNode& surface;
    vector<float> weights;

    int   n_node;
    float zstart;
    float zscale;
    float half_thickness;
    float switch_sharpness;
    float left_right_node;
    float left_right_sharpness;

    vector<float> coeff;
    vector<float> coeff_inner;

    MembraneSurfHBPotential(hid_t grp, CoordNode& protein_hbond_,
                               CoordNode& environment_coverage_,
                               CoordNode& surface_):
        PotentialNode(),
        n_elem               (get_dset_size(1, grp, "hb_index")[0]),
        n_restype            (get_dset_size(1, grp, "weights")[0]),
        hb_index             (n_elem),
        hb_type              (n_elem),
        hb_res               (n_elem),
        protein_hbond        (protein_hbond_),
        environment_coverage (environment_coverage_),
        surface              (surface_),
        weights              (n_restype),
        n_node               (get_dset_size(3, grp, "coeff")[2]),
        zstart               (read_attribute<float>(grp, ".", "z_start" )),
        zscale               (read_attribute<float>(grp, ".", "z_scale" )),
        half_thickness       (read_attribute<float>(grp, ".", "half_thickness" )),
        switch_sharpness     (read_attribute<float>(grp, ".", "switch_sharpness" )),
        left_right_node      (read_attribute<float>(grp, ".", "left_right_node" )),
        left_right_sharpness (read_attribute<float>(grp, ".", "left_right_sharpness" )),
        coeff                (2*2*n_node),
        coeff_inner          (2*2*n_node)
    {
        check_elem_width_lower_bound(protein_hbond, 7);
        check_elem_width_lower_bound(environment_coverage, 1);
        check_size(grp, "hb_type", n_elem);
        check_size(grp, "hb_res",  n_elem);
        check_size(grp, "coeff",       2, 2, n_node);
        check_size(grp, "coeff_inner", 2, 2, n_node);
        if(!(switch_sharpness > 0.f) || half_thickness*switch_sharpness <= 1.f)
            throw string("hb_surf_membrane_potential needs switch_sharpness > 0 and half_thickness above "
                         "1/switch_sharpness, so that the slab weight is 1 at the bilayer centre");

        traverse_dset<1, int> ( grp, "hb_index", [&](size_t n, int x) {
                if(x<0 || x>=protein_hbond.n_elem) throw string("hb_surf_membrane_potential hb_index outside protein_hbond");
                hb_index[n] = x;} );
        traverse_dset<1, int> ( grp, "hb_type",  [&](size_t n, int x) {
                if(x<0 || x>1) throw string("hb_surf_membrane_potential hb_type must be 0 (donor) or 1 (acceptor)");
                hb_type[n]  = x;} );
        traverse_dset<1, int> ( grp, "hb_res",   [&](size_t n, int x) {
                if(x<0 || x>=surface.n_elem || (x+1)*n_restype>environment_coverage.n_elem)
                    throw string("hb_surf_membrane_potential hb_res outside its environment_coverage or surface input");
                hb_res[n]   = x;} );

        traverse_dset<1, float> ( grp, "weights", [&](size_t n, float x) {weights[n] = x;} );

        traverse_dset<3, float>(grp, "coeff", [&](size_t n, size_t l, size_t c, float x)
                                                   { coeff[(n*2+l)*n_node + c] = x;} );

        traverse_dset<3, float>(grp, "coeff_inner", [&](size_t n, size_t l, size_t c, float x)
                                                   { coeff_inner[(n*2+l)*n_node + c] = x;} );
    }

    // The unpaired and paired tables of one set (coeff or coeff_inner) at the H or O: the energy and its derivatives
    // in z and in the H-bond probability.
    Vec<3> tables(const vector<float>& c, int rt, float coord_left, float coord_right,
                  float ll, float lr, float dll, float dlr, float uhb_prob) const {
        float sqr_uhb_prob = sqr(uhb_prob);
        auto  uhb_l = clamped_deBoor_value_and_deriv(c.data() + (rt*2)*n_node,   coord_left,  n_node);
        auto  uhb_r = clamped_deBoor_value_and_deriv(c.data() + (rt*2)*n_node,   coord_right, n_node);
        auto  hb_l  = clamped_deBoor_value_and_deriv(c.data() + (rt*2+1)*n_node, coord_left,  n_node);
        auto  hb_r  = clamped_deBoor_value_and_deriv(c.data() + (rt*2+1)*n_node, coord_right, n_node);
        float f_uhb  = ll*uhb_l.x() + lr*uhb_r.x();
        float df_uhb = (ll*uhb_l.y() - lr*uhb_r.y())*zscale + dll*uhb_l.x() + dlr*uhb_r.x();
        float f_hb   = ll*hb_l.x() + lr*hb_r.x();
        float df_hb  = (ll*hb_l.y() - lr*hb_r.y())*zscale + dll*hb_l.x() + dlr*hb_r.x();
        return make_vec3(sqr_uhb_prob*f_uhb + (1.f-sqr_uhb_prob)*f_hb,
                         sqr_uhb_prob*df_uhb + (1.f-sqr_uhb_prob)*df_hb,
                         2.f*uhb_prob*(f_hb-f_uhb));
    }

    virtual void compute_value(ComputeMode mode) {
        VecArray hb_pos       = protein_hbond.output;
        VecArray hb_sens      = protein_hbond.sens;
        VecArray surf         = surface.output;
        VecArray surf_sens    = surface.sens;
        VecArray env_cov      = environment_coverage.output;
        VecArray env_cov_sens = environment_coverage.sens;

        float pot = 0.f;

        for(int nv=0; nv<n_elem; ++nv) {
            int   rt       = hb_type[nv];
            int   ri       = hb_index[nv];
            int   rr       = hb_res[nv];

            float hb_z     = hb_pos(2, ri);
            float uhb_prob = 1.f-hb_pos(6, ri);  // 1 less the probability that this H or O is in any H-bond

            // burial level
            float bl = 0.0;
            for(int aa: range(n_restype))
                bl += weights[aa] * env_cov(0, rr*n_restype+aa);
            auto sig_bl = compact_sigmoid(bl-2.5, 2.0);

            auto  slab   = compact_sigmoid(fabsf(hb_z)-half_thickness, switch_sharpness);
            float d_slab = hb_z < 0.f ? -slab.y() : slab.y();
            float s      = surf(0, rr);
            float surfv  = slab.x()*s + 1.f-slab.x();
            float outer  = surfv*sig_bl.x();

            auto  sig_left    = compact_sigmoid(hb_z-left_right_node, left_right_sharpness);
            float ll          = sig_left.x();
            float lr          = 1.f-sig_left.x();
            float dll         = sig_left.y();
            float dlr         = -sig_left.y();
            float coord_left  = ( hb_z-zstart)*zscale;
            float coord_right = (-hb_z-zstart)*zscale;

            // energy, d/dz and d/dp of the lipid-facing and the inner tables
            Vec<3> fo = tables(coeff,       rt, coord_left, coord_right, ll, lr, dll, dlr, uhb_prob);
            Vec<3> fi = tables(coeff_inner, rt, coord_left, coord_right, ll, lr, dll, dlr, uhb_prob);
            float  df = fo.x()-fi.x();

            pot += outer*fo.x() + (1.f-outer)*fi.x();

            hb_sens(2, ri)   += outer*fo.y() + (1.f-outer)*fi.y() + d_slab*(s-1.f)*sig_bl.x()*df;
            hb_sens(6, ri)   += outer*fo.z() + (1.f-outer)*fi.z();
            surf_sens(0, rr) += slab.x()*sig_bl.x()*df;
            for(int aa: range(n_restype))
                env_cov_sens(0, rr*n_restype+aa) += weights[aa] * surfv*sig_bl.y()*df;
        }

        potential = pot;
    }

    // parameters are coeff followed by coeff_inner
    virtual std::vector<float> get_param() const override {
        int np = 2*2*n_node;
        vector<float> params(2*np, 0.f);
        for(int n=0;n<np;n++) params[n]    = coeff[n];
        for(int n=0;n<np;n++) params[np+n] = coeff_inner[n];
        return params;
    }

    virtual void set_param(const std::vector<float>& new_params) override {
        int np = 2*2*n_node;
        if(int(new_params.size()) != 2*np)
            throw string("hb_surf_membrane_potential set_param: wrong number of parameters");
        for(int n=0;n<np;n++) coeff[n]       = new_params[n];
        for(int n=0;n<np;n++) coeff_inner[n] = new_params[np+n];
    }

#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {
        int np = 2*2*n_node;
        vector<float> deriv(2*np, 0.f);
        VecArray hb_pos  = protein_hbond.output;
        VecArray surf    = surface.output;
        VecArray env_cov = environment_coverage.output;

        for(int nv=0; nv<n_elem; ++nv) {
            int   rt    = hb_type[nv];
            int   ri    = hb_index[nv];
            int   rr    = hb_res[nv];

            float hb_z  = hb_pos(2, ri);
            float slab  = compact_sigmoid(fabsf(hb_z)-half_thickness, switch_sharpness).x();
            float surfv = slab*surf(0, rr) + 1.f-slab;

            float bl = 0.0;
            for(int aa: range(n_restype))
                bl += weights[aa] * env_cov(0, rr*n_restype+aa);
            float outer = surfv*compact_sigmoid(bl-2.5, 2.0).x();
            float inner = 1.f - outer;

            float ll           = compact_sigmoid(hb_z-left_right_node, left_right_sharpness).x();
            float side[2]      = {ll, 1.f-ll};
            float coord[2]     = {(hb_z-zstart)*zscale, (-hb_z-zstart)*zscale};
            float sqr_uhb_prob = sqr(1.f-hb_pos(6, ri));
            float sqr_hb_prob  = 1.f - sqr_uhb_prob;

            int starting_bin;
            float result[4];
            for (int si: range(2)) {
                clamped_deBoor_coeff_deriv(&starting_bin, result, coord[si], n_node);
                for(int i: range(4)) deriv[(rt*2+0)*n_node+starting_bin+i]    += result[i]*side[si]*sqr_uhb_prob*outer;
                for(int i: range(4)) deriv[(rt*2+1)*n_node+starting_bin+i]    += result[i]*side[si]*sqr_hb_prob*outer;
                for(int i: range(4)) deriv[np+(rt*2+0)*n_node+starting_bin+i] += result[i]*side[si]*sqr_uhb_prob*inner;
                for(int i: range(4)) deriv[np+(rt*2+1)*n_node+starting_bin+i] += result[i]*side[si]*sqr_hb_prob*inner;
            }
        }
        return deriv;
    }
#endif
};

static RegisterNodeType<MembraneSurfHBPotential, 3> membrane_surf_hb_potential_node("hb_surf_membrane_potential");
