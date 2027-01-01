// Device implementations of environment.cpp's coverage, weighted_pos and coupling nodes, and hbond.cpp's
// hbond_coverage
#include "device_interaction_graph.h"
#include "environment_interaction.h"
#include "hbond_interaction.h"

using namespace std;

namespace {

// A coverage node: each output element sums the values of its edges, base1[i1] + add2[i2] naming an edge's element
template <typename IType>
struct DeviceCoverage : public DeviceNode {
    DeviceCoord& out;
    DeviceInteractionGraph<IType> igraph;
    DeviceArray<int> base1, add2;
    DeviceAccum sum;

    DeviceCoverage(DeviceGraph& graph, const string& name, DeviceCoord& out_, const DeviceInteractionData& ig,
            const vector<int>& base1_, const vector<int>& add2_):
        out(out_), igraph(graph, name, ig), base1(base1_), add2(add2_), sum(out_.n_elem) {}

    void compute_value(ComputeMode mode) override {
        igraph.compute_edges();
        sum.zero();
        auto sv = sum.view();
        const int *e1 = igraph.pairlist.edge1.ptr, *e2 = igraph.pairlist.edge2.ptr, *ne = igraph.pairlist.n_edge.ptr;
        const int *b1 = base1.ptr, *a2 = add2.ptr;
        const float* val = igraph.edge_value.ptr;
        int cap = igraph.max_n_edge;
        slots_for(igraph.n_system, cap, ne, DEVICE_LAMBDA (int e) {
            sv.add(b1[e1[e]] + a2[e2[e]], val[e]);
        });
        float* o = out.output.ptr;
        int w = out.row_width;
        parallel_for(out.n_elem, DEVICE_LAMBDA (int i) {o[i*w] = sv.get(i);});
    }

    void propagate_deriv() override {
        auto s = out.sens.view();
        int w = out.row_width;
        const int *e1 = igraph.pairlist.edge1.ptr, *e2 = igraph.pairlist.edge2.ptr, *ne = igraph.pairlist.n_edge.ptr;
        const int *b1 = base1.ptr, *a2 = add2.ptr;
        float* es = igraph.edge_sensitivity.ptr;
        int cap = igraph.max_n_edge;
        slots_for(igraph.n_system, cap, ne, DEVICE_LAMBDA (int e) {
            es[e] = s.get((b1[e1[e]] + a2[e2[e]])*w);
        });
        igraph.propagate_derivatives();
    }
};


struct DeviceWeightedPos : public DeviceNode {
    DeviceCoord &out, &pos, &energy;
    DeviceArray<int> index_pos, index_weight;

    DeviceWeightedPos(DeviceCoord& out_, DeviceCoord& pos_, DeviceCoord& energy_, const vector<int>& index_pos_,
            const vector<int>& index_weight_):
        out(out_), pos(pos_), energy(energy_), index_pos(index_pos_), index_weight(index_weight_) {}

    void compute_value(ComputeMode mode) override {
        VecArray x = pos.value(), en = energy.value();
        float* o = out.output.ptr;
        int w = out.row_width;
        const int *ip = index_pos.ptr, *iw = index_weight.ptr;
        parallel_for(out.n_elem, DEVICE_LAMBDA (int ne) {
            o[ne*w+0] = x(0,ip[ne]);
            o[ne*w+1] = x(1,ip[ne]);
            o[ne*w+2] = x(2,ip[ne]);
            o[ne*w+3] = expf(-en(0,iw[ne]));
        });
    }

    void propagate_deriv() override {
        auto s = out.sens.view(), ps = pos.sens.view(), es = energy.sens.view();
        const float* o = out.output.ptr;
        int w = out.row_width, wp = pos.row_width, we = energy.row_width;
        const int *ip = index_pos.ptr, *iw = index_weight.ptr;
        parallel_for(out.n_elem, DEVICE_LAMBDA (int ne) {
            for(int d=0; d<3; ++d) ps.add(ip[ne]*wp+d, s.get(ne*w+d));
            es.add(iw[ne]*we, -(o[ne*w+3]*s.get(ne*w+3)));  // exponential derivative
        });
    }
};


struct DeviceSigmoidCoupling : public DeviceNode {
    AccumView potential;
    DeviceCoord& input;
    int n_restype;
    DeviceArray<float> scale, center, sharpness, weights;
    DeviceArray<int> coupling_type, residue_input, residue_system;

    DeviceSigmoidCoupling(AccumView potential_, DeviceCoord& input_, int n_restype_, const vector<float>& scale_,
            const vector<float>& center_, const vector<float>& sharpness_, const vector<float>& weights_,
            const vector<int>& coupling_type_, const vector<int>& residue_input_, const vector<int>& residue_system_):
        potential(potential_), input(input_), n_restype(n_restype_), scale(scale_), center(center_),
        sharpness(sharpness_), weights(weights_), coupling_type(coupling_type_), residue_input(residue_input_),
        residue_system(residue_system_) {}

    void compute_value(ComputeMode mode) override {
        VecArray in = input.value();
        auto is = input.sens.view(), pot = potential;
        bool want_pot = mode == PotentialAndDerivMode;
        int nt = n_restype, wi = input.row_width;
        const float *sc = scale.ptr, *ce = center.ptr, *sh = sharpness.ptr, *wt = weights.ptr;
        const int *ct = coupling_type.ptr, *ri = residue_input.ptr, *sys = residue_system.ptr;
        parallel_for(int(coupling_type.n), DEVICE_LAMBDA (int nr) {
            float wnumber = 0.0;
            int ctype = ct[nr];
            for(int aa=0; aa<nt; ++aa)
                wnumber += wt[ctype*nt+aa] * in(0, ri[nr]+aa);
            auto out = compact_sigmoid(wnumber-ce[ctype], sh[ctype]);

            if(want_pot) pot.add(sys[nr], sc[ctype] * out.x());
            for(int aa=0; aa<nt; ++aa)
                is.add((ri[nr]+aa)*wi, wt[ctype*nt+aa] * sc[ctype] * out.y());
        });
    }
};


struct DeviceBackboneSigmoidCoupling : public DeviceNode {
    AccumView potential;
    DeviceCoord &env_sc, &env_hb;
    int n_restype;
    float scale, center, sharpness, hbond_weight;
    DeviceArray<float> weights;
    DeviceArray<int> site_sc, site_hb, site_system;

    DeviceBackboneSigmoidCoupling(AccumView potential_, DeviceCoord& env_sc_, DeviceCoord& env_hb_, int n_restype_,
            float scale_, float center_, float sharpness_, float hbond_weight_, const vector<float>& weights_,
            const vector<int>& site_sc_, const vector<int>& site_hb_, const vector<int>& site_system_):
        potential(potential_), env_sc(env_sc_), env_hb(env_hb_), n_restype(n_restype_), scale(scale_),
        center(center_), sharpness(sharpness_), hbond_weight(hbond_weight_), weights(weights_),
        site_sc(site_sc_), site_hb(site_hb_), site_system(site_system_) {}

    void compute_value(ComputeMode mode) override {
        VecArray sc = env_sc.value(), hb = env_hb.value();
        auto ss = env_sc.sens.view(), hs = env_hb.sens.view(), pot = potential;
        bool want_pot = mode == PotentialAndDerivMode;
        int nt = n_restype, wsc = env_sc.row_width, whb = env_hb.row_width;
        float sca = scale, cen = center, sha = sharpness, hbw = hbond_weight;
        const float* wt = weights.ptr;
        const int *isc = site_sc.ptr, *ihb = site_hb.ptr, *sys = site_system.ptr;
        parallel_for(int(site_sc.n), DEVICE_LAMBDA (int nr) {
            float bl = 0.0;
            for(int aa=0; aa<nt; ++aa)
                bl += wt[aa] * sc(0, isc[nr]+aa);
            bl += hbw*hb(0, ihb[nr]);
            auto out = compact_sigmoid(bl-cen, sha);

            if(want_pot) pot.add(sys[nr], sca * out.x());
            auto d_pot  = sca * out.y();
            for(int aa=0; aa<nt; ++aa)
                ss.add((isc[nr]+aa)*wsc, wt[aa] * d_pot);
            hs.add(ihb[nr]*whb, hbw* d_pot);
        });
    }
};


struct DeviceNonlinearCoupling : public DeviceNode {
    AccumView potential;
    DeviceCoord& input;
    int n_restype, n_coeff;
    float spline_offset, spline_inv_dx;
    DeviceArray<float> coeff, weights;
    DeviceArray<int> coupling_type, residue_input, residue_system;

    DeviceNonlinearCoupling(AccumView potential_, DeviceCoord& input_, int n_restype_, int n_coeff_,
            float spline_offset_, float spline_inv_dx_, const vector<float>& coeff_,
            const vector<float>& weights_, const vector<int>& coupling_type_,
            const vector<int>& residue_input_, const vector<int>& residue_system_):
        potential(potential_), input(input_), n_restype(n_restype_), n_coeff(n_coeff_),
        spline_offset(spline_offset_), spline_inv_dx(spline_inv_dx_), coeff(coeff_), weights(weights_),
        coupling_type(coupling_type_), residue_input(residue_input_), residue_system(residue_system_) {}

    void compute_value(ComputeMode mode) override {
        VecArray in = input.value();
        auto is = input.sens.view(), pot = potential;
        bool want_pot = mode == PotentialAndDerivMode;
        int nt = n_restype, nc = n_coeff, wi = input.row_width;
        float off = spline_offset, inv_dx = spline_inv_dx;
        const float *co = coeff.ptr, *wt = weights.ptr;
        const int *ct = coupling_type.ptr, *ri = residue_input.ptr, *sys = residue_system.ptr;
        parallel_for(int(coupling_type.n), DEVICE_LAMBDA (int nr) {
            float wnumber = 0.f;
            int ctype = ct[nr];
            for(int aa=0; aa<nt; ++aa)
                wnumber += wt[ctype*nt+aa] * in(0, ri[nr]+aa);
            float coord = (wnumber - off)*inv_dx;
            int i0;
            float b[4], db[4];
            clamped_deBoor_basis_and_deriv(i0, b, db, coord, nc);
            const float* c = co + ctype*nc + i0;
            float val = b[0]*c[0] + b[1]*c[1] + b[2]*c[2] + b[3]*c[3];
            float dv  = (db[0]*c[0] + db[1]*c[1] + db[2]*c[2] + db[3]*c[3]) * inv_dx;
            if(want_pot) pot.add(sys[nr], val);
            for(int aa=0; aa<nt; ++aa)
                is.add((ri[nr]+aa)*wi, wt[ctype*nt+aa] * dv);
        });
    }
};


struct DeviceBackboneBurialPairingSpline : public DeviceNode {
    AccumView potential;
    DeviceCoord &env_sc, &protein_hbond;
    int n_restype, n_cov, n_pair;
    float cov_offset, cov_inv_dx, pair_offset, pair_inv_dx;
    DeviceArray<float> coeff, weights;
    DeviceArray<int> site_type, site_sc, site_hb, site_system;

    DeviceBackboneBurialPairingSpline(AccumView potential_, DeviceCoord& env_sc_, DeviceCoord& protein_hbond_,
            int n_restype_, int n_cov_, int n_pair_, float cov_offset_, float cov_inv_dx_,
            float pair_offset_, float pair_inv_dx_, const vector<float>& coeff_, const vector<float>& weights_,
            const vector<int>& site_type_, const vector<int>& site_sc_, const vector<int>& site_hb_,
            const vector<int>& site_system_):
        potential(potential_), env_sc(env_sc_), protein_hbond(protein_hbond_),
        n_restype(n_restype_), n_cov(n_cov_), n_pair(n_pair_),
        cov_offset(cov_offset_), cov_inv_dx(cov_inv_dx_), pair_offset(pair_offset_), pair_inv_dx(pair_inv_dx_),
        coeff(coeff_), weights(weights_), site_type(site_type_), site_sc(site_sc_), site_hb(site_hb_),
        site_system(site_system_) {}

    void compute_value(ComputeMode mode) override {
        VecArray sc = env_sc.value(), hb = protein_hbond.value();
        auto ss = env_sc.sens.view(), hs = protein_hbond.sens.view(), pot = potential;
        bool want_pot = mode == PotentialAndDerivMode;
        int nt = n_restype, nc = n_cov, np = n_pair, wsc = env_sc.row_width, whb = protein_hbond.row_width;
        float coff = cov_offset, cinv = cov_inv_dx, poff = pair_offset, pinv = pair_inv_dx;
        const float *co = coeff.ptr, *wt = weights.ptr;
        const int *st = site_type.ptr, *isc = site_sc.ptr, *ihb = site_hb.ptr, *sys = site_system.ptr;
        parallel_for(int(site_sc.n), DEVICE_LAMBDA (int nr) {
            float cov = 0.f;
            for(int aa=0; aa<nt; ++aa) cov += wt[aa] * sc(0, isc[nr]+aa);
            float pair = hb(6, ihb[nr]);

            int ic0, ip0;
            float bc[4], dbc[4], bp[4], dbp[4];
            clamped_deBoor_basis_and_deriv(ic0, bc, dbc, (cov  - coff)*cinv, nc);
            clamped_deBoor_basis_and_deriv(ip0, bp, dbp, (pair - poff)*pinv, np);

            const float* c = co + st[nr]*nc*np;
            float e = 0.f, dc = 0.f, dp = 0.f;
            for(int a=0; a<4; ++a) {
                const float* row = c + (ic0 + a)*np + ip0;
                float r_val = bp[0]*row[0] + bp[1]*row[1] + bp[2]*row[2] + bp[3]*row[3];
                float r_dp  = dbp[0]*row[0] + dbp[1]*row[1] + dbp[2]*row[2] + dbp[3]*row[3];
                e  += bc[a]*r_val;
                dc += dbc[a]*r_val;
                dp += bc[a]*r_dp;
            }
            if(want_pot) pot.add(sys[nr], e);
            float d_cov  = cinv * dc;
            float d_pair = pinv * dp;
            for(int aa=0; aa<nt; ++aa) ss.add((isc[nr]+aa)*wsc, wt[aa] * d_cov);
            hs.add(ihb[nr]*whb + 6, d_pair);
        });
    }
};

}

DeviceNode* device_environment_coverage(DeviceGraph& graph, DeviceCoord& out, const DeviceInteractionData& ig,
        const vector<int>& base1, const vector<int>& add2) {
    return new DeviceCoverage<EnvironmentCoverageInteraction>(graph, "environment_coverage", out, ig, base1, add2);
}
DeviceNode* device_hbond_environment_coverage(DeviceGraph& graph, DeviceCoord& out, const DeviceInteractionData& ig,
        const vector<int>& base1, const vector<int>& add2) {
    return new DeviceCoverage<HbondEnvironmentCoverageInteraction>(graph, "hb_environment_coverage", out, ig,
            base1, add2);
}
DeviceNode* device_hbond_backbone_coverage(DeviceGraph& graph, DeviceCoord& out, const DeviceInteractionData& ig,
        const vector<int>& base1, const vector<int>& add2) {
    return new DeviceCoverage<HbondEnvironmentCoverageInteraction2>(graph, "hbbb_coverage", out, ig, base1, add2);
}
DeviceNode* device_hbond_coverage(DeviceGraph& graph, DeviceCoord& out, const DeviceInteractionData& ig,
        const vector<int>& base1, const vector<int>& add2) {
    return new DeviceCoverage<HBondCoverageInteraction>(graph, "hbond_coverage", out, ig, base1, add2);
}
DeviceNode* device_weighted_pos(DeviceCoord& out, DeviceCoord& pos, DeviceCoord& energy,
        const vector<int>& index_pos, const vector<int>& index_weight) {
    return new DeviceWeightedPos(out, pos, energy, index_pos, index_weight);
}
DeviceNode* device_sigmoid_coupling(AccumView potential, DeviceCoord& input, int n_restype,
        const vector<float>& scale, const vector<float>& center, const vector<float>& sharpness,
        const vector<float>& weights, const vector<int>& coupling_type,
        const vector<int>& residue_input, const vector<int>& residue_system) {
    return new DeviceSigmoidCoupling(potential, input, n_restype, scale, center, sharpness, weights, coupling_type,
            residue_input, residue_system);
}
DeviceNode* device_nonlinear_coupling(AccumView potential, DeviceCoord& input, int n_restype, int n_coeff,
        float spline_offset, float spline_inv_dx, const vector<float>& coeff,
        const vector<float>& weights, const vector<int>& coupling_type,
        const vector<int>& residue_input, const vector<int>& residue_system) {
    return new DeviceNonlinearCoupling(potential, input, n_restype, n_coeff, spline_offset, spline_inv_dx, coeff,
            weights, coupling_type, residue_input, residue_system);
}
DeviceNode* device_bb_sigmoid_coupling(AccumView potential, DeviceCoord& env_sc, DeviceCoord& env_hb, int n_restype,
        float scale, float center, float sharpness, float hbond_weight, const vector<float>& weights,
        const vector<int>& site_sc, const vector<int>& site_hb, const vector<int>& site_system) {
    return new DeviceBackboneSigmoidCoupling(potential, env_sc, env_hb, n_restype, scale, center, sharpness,
            hbond_weight, weights, site_sc, site_hb, site_system);
}
DeviceNode* device_bb_burial_pairing_spline(AccumView potential, DeviceCoord& env_sc, DeviceCoord& protein_hbond,
        int n_restype, int n_cov, int n_pair, float cov_offset, float cov_inv_dx,
        float pair_offset, float pair_inv_dx, const vector<float>& coeff,
        const vector<float>& weights, const vector<int>& site_type,
        const vector<int>& site_sc, const vector<int>& site_hb, const vector<int>& site_system) {
    return new DeviceBackboneBurialPairingSpline(potential, env_sc, protein_hbond, n_restype, n_cov, n_pair,
            cov_offset, cov_inv_dx, pair_offset, pair_inv_dx, coeff, weights, site_type, site_sc, site_hb, site_system);
}
