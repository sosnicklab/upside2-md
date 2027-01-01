#include "deriv_engine.h"
#include "interaction_graph.h"
#include "cg_pair_interaction.h"
#include "device_nodes.h"

using namespace std;
using namespace h5;

namespace {

//! The CG-DM long-range side-chain pair term: a plain sum over residue pairs out to 17.5 A, on the bead a
//! residue's rotamer states merge to at their Dunbrack priors.  It sits outside belief propagation, which
//! is what makes the split pay: the merged bead has no state to solve for, so the solver carries only the
//! 7 A table and this term costs one edge per residue pair whatever the rotamer counts are.  The tail it
//! carries was measured to depend on the state by at most 0.2 kT (`upside4/findings.md` 4.3).
struct CGLongPair : public PotentialNode {
    InteractionGraph<CGLongPairInteraction> igraph;

    CGLongPair(hid_t grp, CoordNode& bead_):
        PotentialNode(),
        igraph(open_group(grp,"pair_interaction").get(), &bead_)
    {}

    virtual void compute_value(ComputeMode mode) override {
        igraph.compute_edges();

        float pot = 0.f;
        for(int ne: range(igraph.n_edge)) {
            pot += igraph.edge_value[ne];
            igraph.edge_sensitivity[ne] = 1.f;   // the energy is the plain sum, so every edge weighs 1
        }
        potential = pot;

        igraph.propagate_derivatives();
    }

    virtual std::vector<float> get_param() const override {return igraph.get_param();}
#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {return igraph.get_param_deriv();}
#endif
    virtual void set_param(const std::vector<float>& new_param) override {igraph.set_param(new_param);}

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) override {
        vector<const InteractionGraph<CGLongPairInteraction>*> igs;
        for(auto s: systems) igs.push_back(&static_cast<CGLongPair&>(*s).igraph);
        return device_cg_pair_long(g, g.potential_of(*this), device_interaction_data(g, igs));
    }
};
static RegisterNodeType<CGLongPair,1> cg_pair_long_node("cg_pair_long");

}
