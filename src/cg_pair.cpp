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


//! Per-residue spherical backbone bead (mass-weighted COM of N, CA, C[, O]) paired with that residue's
//! continuous backbone H-bond occupancy h in [0, 1] from `protein_hbond`, output as 4 floats (x, y, z, h).
struct CGBBBead : public CoordNode {
    struct Site {
        int atom[4];
        float weight[4];
        int donor;      // protein_hbond row of this residue's donor, or -1
        int acceptor;   // protein_hbond row of this residue's acceptor, or -1
    };

    CoordNode &pos, &protein_hbond;
    int n_site;
    vector<Site> sites;

    CGBBBead(hid_t grp, CoordNode& pos_, CoordNode& protein_hbond_):
        CoordNode(get_dset_size(2, grp, "bb_atoms")[0], 4),
        pos(pos_), protein_hbond(protein_hbond_),
        n_site(get_dset_size(2, grp, "bb_atoms")[0]),
        sites(n_site)
    {
        check_size(grp, "bb_atoms",    n_site, 4);
        check_size(grp, "bb_weights",  n_site, 4);
        check_size(grp, "hb_donor",    n_site);
        check_size(grp, "hb_acceptor", n_site);

        traverse_dset<2,int  >(grp, "bb_atoms",    [&](size_t r, size_t k, int   x) {
                if(x<0 || x>=pos.n_elem) throw string("cg_bb_bead bb_atoms outside pos");
                sites[r].atom[k] = x;});
        traverse_dset<2,float>(grp, "bb_weights",  [&](size_t r, size_t k, float x) {
                sites[r].weight[k] = x;});
        traverse_dset<1,int  >(grp, "hb_donor",    [&](size_t r, int x) {
                if(x!=-1 && (x<0 || x>=protein_hbond.n_elem)) throw string("cg_bb_bead hb_donor outside protein_hbond");
                sites[r].donor = x;});
        traverse_dset<1,int  >(grp, "hb_acceptor", [&](size_t r, int x) {
                if(x!=-1 && (x<0 || x>=protein_hbond.n_elem)) throw string("cg_bb_bead hb_acceptor outside protein_hbond");
                sites[r].acceptor = x;});
    }

    virtual void compute_value(ComputeMode mode) override {
        VecArray x = pos.output;
        VecArray pp = protein_hbond.output;
        for(int r=0; r<n_site; ++r) {
            const auto& s = sites[r];
            Vec<3> com = make_zero<3>();
            for(int k=0; k<4; ++k) {
                if(s.weight[k] != 0.f) com += s.weight[k]*load_vec<3>(x, s.atom[k]);
            }
            float h = 0.f;
            if(s.donor >= 0 && s.acceptor >= 0) h = 0.5f*(pp(6, s.donor) + pp(6, s.acceptor));
            else if(s.donor >= 0)               h = pp(6, s.donor);
            else if(s.acceptor >= 0)            h = pp(6, s.acceptor);

            output(0, r) = com[0];
            output(1, r) = com[1];
            output(2, r) = com[2];
            output(3, r) = h;
        }
    }

    virtual void propagate_deriv() override {
        VecArray ps = pos.sens;
        VecArray pps = protein_hbond.sens;
        for(int r=0; r<n_site; ++r) {
            const auto& s = sites[r];
            Vec<3> s_pos = load_vec<3>(sens, r);
            for(int k=0; k<4; ++k) {
                if(s.weight[k] != 0.f) update_vec(ps, s.atom[k], s.weight[k]*s_pos);
            }
            float s_h = sens(3, r);
            if(s.donor >= 0 && s.acceptor >= 0) {
                pps(6, s.donor)    += 0.5f*s_h;
                pps(6, s.acceptor) += 0.5f*s_h;
            } else if(s.donor >= 0) {
                pps(6, s.donor)    += s_h;
            } else if(s.acceptor >= 0) {
                pps(6, s.acceptor) += s_h;
            }
        }
    }

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) override {
        auto &cp = g.coord(pos), &chb = g.coord(protein_hbond);
        vector<int> atoms, donors, acceptors;
        vector<float> weights;
        for(int ns: range(g.n_system)) {
            auto& n = static_cast<CGBBBead&>(*systems[ns]);
            for(auto& s: n.sites) {
                for(int k=0; k<4; ++k) {
                    atoms.push_back(cp.offset[ns] + s.atom[k]);
                    weights.push_back(s.weight[k]);
                }
                donors.push_back(   s.donor    >= 0 ? chb.offset[ns] + s.donor    : -1);
                acceptors.push_back(s.acceptor >= 0 ? chb.offset[ns] + s.acceptor : -1);
            }
        }
        return device_cg_bb_bead(g.coord(*this), cp, chb, atoms, weights, donors, acceptors);
    }
};
static RegisterNodeType<CGBBBead,2> cg_bb_bead_node("cg_bb_bead");


//! CG-DM side-chain to backbone 1-body energy node: sums `CGBBSCInteraction` over foreign backbone beads
//! for each rotamer state element, feeding directly into `cg_pair_short` as a 1-body argument.
struct CGBBSC : public CoordNode {
    InteractionGraph<CGBBSCInteraction> igraph;
    int n_sc;

    CGBBSC(hid_t grp, CoordNode& bb_bead_, CoordNode& sc_bead_):
        CoordNode(get_dset_size(1, grp, "index2")[0], 1),
        igraph(grp, &bb_bead_, &sc_bead_),
        n_sc(igraph.n_elem2)
    {}

    virtual void compute_value(ComputeMode mode) override {
        igraph.compute_edges();
        fill(output, 0.f);
        for(int ne=0; ne<igraph.n_edge; ++ne)
            output(0, igraph.edge_indices2[ne]) += igraph.edge_value[ne];
    }

    virtual void propagate_deriv() override {
        for(int ne: range(igraph.n_edge))
            igraph.edge_sensitivity[ne] = sens(0, igraph.edge_indices2[ne]);
        igraph.propagate_derivatives();
    }

    virtual std::vector<float> get_param() const override {return igraph.get_param();}
#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {return igraph.get_param_deriv();}
#endif
    virtual void set_param(const std::vector<float>& new_param) override {igraph.set_param(new_param);}

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) override {
        auto& out = g.coord(*this);
        vector<const InteractionGraph<CGBBSCInteraction>*> igs;
        vector<int> add2;
        for(int ns: range(g.n_system)) {
            auto& n = static_cast<CGBBSC&>(*systems[ns]);
            igs.push_back(&n.igraph);
            for(int i: range(n.igraph.n_elem2)) add2.push_back(out.offset[ns] + i);
        }
        return device_cg_bb_sc(g, out, device_interaction_data(g, igs), add2);
    }
};
static RegisterNodeType<CGBBSC,2> cg_bb_sc_node("cg_bb_sc");

}
