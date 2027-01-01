// Device implementation of cg_pair.cpp's CGLongPair: the CG-DM long-range residue pair energy.  It is the plain
// sum of the graph's edges, so every edge's sensitivity is one and there is no solver between the edges and the
// energy, which is what separates it from the short-range term (device_rotamer.cu).
#include "device_interaction_graph.h"
#include "cg_pair_interaction.h"

using namespace std;

namespace {

struct DeviceCGLongPair : public DeviceNode {
    AccumView potential;
    DeviceInteractionGraph<CGLongPairInteraction> igraph;

    DeviceCGLongPair(DeviceGraph& graph, AccumView potential_, const DeviceInteractionData& ig):
        potential(potential_), igraph(graph, "cg_pair_long", ig) {}

    void compute_value(ComputeMode mode) override {
        igraph.compute_edges();

        auto pot = potential;
        bool want_pot = mode == PotentialAndDerivMode;
        const int* ne = igraph.pairlist.n_edge.ptr;
        const float* val = igraph.edge_value.ptr;
        float* es = igraph.edge_sensitivity.ptr;
        int cap = igraph.max_n_edge;
        slots_for(igraph.n_system, cap, ne, DEVICE_LAMBDA (int e) {
            if(want_pot) pot.add(e/cap, val[e]);
            es[e] = 1.f;
        });
        igraph.propagate_derivatives();
    }
};

struct DeviceCGBBBead : public DeviceNode {
    DeviceCoord &out, &pos, &protein_hbond;
    DeviceArray<int> atoms, donors, acceptors;
    DeviceArray<float> weights;

    DeviceCGBBBead(DeviceCoord& out_, DeviceCoord& pos_, DeviceCoord& protein_hbond_,
            const vector<int>& atoms_, const vector<float>& weights_,
            const vector<int>& donors_, const vector<int>& acceptors_):
        out(out_), pos(pos_), protein_hbond(protein_hbond_),
        atoms(atoms_), donors(donors_), acceptors(acceptors_), weights(weights_) {}

    void compute_value(ComputeMode /*mode*/) override {
        VecArray x = pos.value(), pp = protein_hbond.value();
        float* o = out.output.ptr;
        int w = out.row_width;
        const int *a = atoms.ptr, *dn = donors.ptr, *ac = acceptors.ptr;
        const float* wt = weights.ptr;
        parallel_for(int(donors.n), DEVICE_LAMBDA (int r) {
            Vec<3> com = make_zero<3>();
            for(int k=0; k<4; ++k) {
                float wk = wt[4*r+k];
                if(wk != 0.f) com += wk*load_vec<3>(x, a[4*r+k]);
            }
            int d = dn[r], acc = ac[r];
            float h = 0.f;
            if(d >= 0 && acc >= 0) h = 0.5f*(pp(6, d) + pp(6, acc));
            else if(d >= 0)        h = pp(6, d);
            else if(acc >= 0)      h = pp(6, acc);

            o[r*w+0] = com[0];
            o[r*w+1] = com[1];
            o[r*w+2] = com[2];
            o[r*w+3] = h;
        });
    }

    void propagate_deriv() override {
        auto s = out.sens.view(), ps = pos.sens.view(), pps = protein_hbond.sens.view();
        int w = out.row_width, wp = pos.row_width, whb = protein_hbond.row_width;
        const int *a = atoms.ptr, *dn = donors.ptr, *ac = acceptors.ptr;
        const float* wt = weights.ptr;
        parallel_for(int(donors.n), DEVICE_LAMBDA (int r) {
            float sx = s.get(r*w+0), sy = s.get(r*w+1), sz = s.get(r*w+2), sh = s.get(r*w+3);
            for(int k=0; k<4; ++k) {
                float wk = wt[4*r+k];
                if(wk != 0.f) {
                    int idx = a[4*r+k]*wp;
                    ps.add(idx+0, wk*sx);
                    ps.add(idx+1, wk*sy);
                    ps.add(idx+2, wk*sz);
                }
            }
            int d = dn[r], acc = ac[r];
            if(d >= 0 && acc >= 0) {
                pps.add(d*whb+6,   0.5f*sh);
                pps.add(acc*whb+6, 0.5f*sh);
            } else if(d >= 0) {
                pps.add(d*whb+6,   sh);
            } else if(acc >= 0) {
                pps.add(acc*whb+6, sh);
            }
        });
    }
};

struct DeviceCGBBSC : public DeviceNode {
    DeviceCoord& out;
    DeviceInteractionGraph<CGBBSCInteraction> igraph;
    DeviceArray<int> add2;
    DeviceAccum sum;

    DeviceCGBBSC(DeviceGraph& graph, DeviceCoord& out_, const DeviceInteractionData& ig,
            const vector<int>& add2_):
        out(out_), igraph(graph, "cg_bb_sc", ig), add2(add2_), sum(out_.n_elem) {}

    void compute_value(ComputeMode /*mode*/) override {
        igraph.compute_edges();
        sum.zero();
        auto sv = sum.view();
        const int *e2 = igraph.pairlist.edge2.ptr, *ne = igraph.pairlist.n_edge.ptr;
        const int *a2 = add2.ptr;
        const float* val = igraph.edge_value.ptr;
        int cap = igraph.max_n_edge;
        slots_for(igraph.n_system, cap, ne, DEVICE_LAMBDA (int e) {
            sv.add(a2[e2[e]], val[e]);
        });
        float* o = out.output.ptr;
        int w = out.row_width;
        parallel_for(out.n_elem, DEVICE_LAMBDA (int i) {o[i*w] = sv.get(i);});
    }

    void propagate_deriv() override {
        auto s = out.sens.view();
        int w = out.row_width;
        const int *e2 = igraph.pairlist.edge2.ptr, *ne = igraph.pairlist.n_edge.ptr;
        const int *a2 = add2.ptr;
        float* es = igraph.edge_sensitivity.ptr;
        int cap = igraph.max_n_edge;
        slots_for(igraph.n_system, cap, ne, DEVICE_LAMBDA (int e) {
            es[e] = s.get(a2[e2[e]]*w);
        });
        igraph.propagate_derivatives();
    }
};

}

DeviceNode* device_cg_pair_long(DeviceGraph& graph, AccumView potential, const DeviceInteractionData& ig) {
    return new DeviceCGLongPair(graph, potential, ig);
}

DeviceNode* device_cg_bb_bead(DeviceCoord& out, DeviceCoord& pos, DeviceCoord& protein_hbond,
        const vector<int>& atoms, const vector<float>& weights,
        const vector<int>& donors, const vector<int>& acceptors) {
    return new DeviceCGBBBead(out, pos, protein_hbond, atoms, weights, donors, acceptors);
}

DeviceNode* device_cg_bb_sc(DeviceGraph& graph, DeviceCoord& out, const DeviceInteractionData& ig,
        const vector<int>& add2) {
    return new DeviceCGBBSC(graph, out, ig, add2);
}
