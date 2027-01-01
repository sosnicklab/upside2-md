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


//! Prior-weighted per-residue burial density paired with each merged CG residue bead: outputs 4 floats
//! (x, y, z, N_i) for `cg_density_pair` (Stage A D2 and CG-AA two-limit burial mixing).  Because `env_cov`
//! comes from prior-weighted rotamers rather than the BP solution, there is no circular dependence with BP.
struct CGResidueDensity : public CoordNode {
    CoordNode &bead, &env_cov;
    int n_restype;
    vector<int> bead_index;
    vector<int> residue_index;
    vector<int> coupling_types;
    vector<float> weights;

    CGResidueDensity(hid_t grp, CoordNode& bead_, CoordNode& env_cov_):
        CoordNode(get_dset_size(1, grp, "residue_index")[0], 4),
        bead(bead_), env_cov(env_cov_),
        n_restype(read_attribute<int>(grp, ".", "num_aa_types")),
        bead_index(n_elem),
        residue_index(n_elem),
        coupling_types(n_elem),
        weights(n_restype*n_restype)
    {
        if(bead.elem_width < 3) throw string("cg_residue_density needs bead with at least 3 dims");
        check_elem_width(env_cov, 1);
        check_size(grp, "bead_index",     n_elem);
        check_size(grp, "coupling_types", n_elem);
        check_size(grp, "weights",        n_restype*n_restype);
        int n_res_cov = env_cov.n_elem / n_restype;
        if(env_cov.n_elem != n_res_cov*n_restype)
            throw string("cg_residue_density env_cov size is not a multiple of num_aa_types");

        traverse_dset<1,int  >(grp, "bead_index",     [&](size_t i, int x) {
            if(x < 0 || x >= bead.n_elem) throw string("cg_residue_density bead_index out of range");
            bead_index[i] = x;
        });
        traverse_dset<1,int  >(grp, "residue_index",  [&](size_t i, int x) {
            if(x < 0 || x >= n_res_cov) throw string("cg_residue_density residue_index out of range");
            residue_index[i] = x;
        });
        traverse_dset<1,int  >(grp, "coupling_types", [&](size_t i, int x) {
            if(x < 0 || x >= n_restype) throw string("cg_residue_density coupling_types out of range");
            coupling_types[i] = x;
        });
        traverse_dset<1,float>(grp, "weights", [&](size_t i, float x) {weights[i] = x;});
    }

    virtual void compute_value(ComputeMode mode) override {
        for(int i=0; i<n_elem; ++i) {
            int bi = bead_index[i], ri = residue_index[i], ct = coupling_types[i];
            output(0, i) = bead.output(0, bi);
            output(1, i) = bead.output(1, bi);
            output(2, i) = bead.output(2, bi);
            float n_val = 0.f;
            for(int aa=0; aa<n_restype; ++aa)
                n_val += weights[ct*n_restype + aa] * env_cov.output(0, ri*n_restype + aa);
            output(3, i) = n_val;
        }
    }

    virtual void propagate_deriv() override {
        for(int i=0; i<n_elem; ++i) {
            int bi = bead_index[i], ri = residue_index[i], ct = coupling_types[i];
            bead.sens(0, bi) += sens(0, i);
            bead.sens(1, bi) += sens(1, i);
            bead.sens(2, bi) += sens(2, i);
            float sn = sens(3, i);
            for(int aa=0; aa<n_restype; ++aa)
                env_cov.sens(0, ri*n_restype + aa) += weights[ct*n_restype + aa] * sn;
        }
    }

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) override {
        auto &cb = g.coord(bead), &cc = g.coord(env_cov);
        vector<int> bidx, cfirst, ctypes;
        for(int ns: range(g.n_system)) {
            auto& n = static_cast<CGResidueDensity&>(*systems[ns]);
            if(n.weights != weights || n.n_restype != n_restype)
                throw string("the device engine shares cg_residue_density's weights between systems");
            for(int i: range(n.n_elem)) {
                bidx.push_back(cb.offset[ns] + n.bead_index[i]);
                cfirst.push_back(cc.offset[ns] + n.residue_index[i]*n_restype);
                ctypes.push_back(n.coupling_types[i]);
            }
        }
        return device_cg_residue_density(g.coord(*this), cb, cc, n_restype, weights, bidx, cfirst, ctypes);
    }
};
static RegisterNodeType<CGResidueDensity,2> cg_residue_density_node("cg_residue_density");


//! Stage A D2 (`upside3.md` 8.3.5) / CG-AA density-switched side-chain pair potential: plain sum of
//! `CGDensityPairInteraction` over residue pairs out to 10.5 A, outside belief propagation.
struct CGDensityPair : public PotentialNode {
    InteractionGraph<CGDensityPairInteraction> igraph;

    CGDensityPair(hid_t grp, CoordNode& residue_density_):
        PotentialNode(),
        igraph(open_group(grp, "pair_interaction").get(), &residue_density_)
    {}

    virtual void compute_value(ComputeMode mode) override {
        igraph.compute_edges();
        float pot = 0.f;
        for(int ne: range(igraph.n_edge)) {
            pot += igraph.edge_value[ne];
            igraph.edge_sensitivity[ne] = 1.f;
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
        vector<const InteractionGraph<CGDensityPairInteraction>*> igs;
        for(auto s: systems) igs.push_back(&static_cast<CGDensityPair&>(*s).igraph);
        return device_cg_density_pair(g, g.potential_of(*this), device_interaction_data(g, igs));
    }
};
static RegisterNodeType<CGDensityPair,1> cg_density_pair_node("cg_density_pair");

}
