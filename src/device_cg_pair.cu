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

}

DeviceNode* device_cg_pair_long(DeviceGraph& graph, AccumView potential, const DeviceInteractionData& ig) {
    return new DeviceCGLongPair(graph, potential, ig);
}
