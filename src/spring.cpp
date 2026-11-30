#include "deriv_engine.h"
#include "timing.h"
#include "state_logger.h"
#include "device_nodes.h"
#include <iostream>

using namespace h5;
using namespace std;

struct Spring : public PotentialNode
{
    struct Params {
        index_t id;
        float equil_dist;
        float spring_const;
    };

    int n_elem;
    CoordNode& pos;
    vector<Params> params;
    int dim1;
    bool pbc;
    float box_len;

    Spring(hid_t grp, CoordNode& pos_):
        PotentialNode(),
        n_elem(get_dset_size(1, grp, "id")[0]), 
	pos(pos_), 
	params(n_elem),
        dim1( read_attribute<int>(grp, ".", "dim1") ),
        pbc(  read_attribute<int>(grp, ".", "pbc") ),
        box_len(read_attribute<float>(grp, ".", "box_len") )
    {
        check_size(grp, "equil_dist",   n_elem);
        check_size(grp, "spring_const", n_elem);

        auto& p = params;
        if(dim1<0 || dim1>=pos.elem_width) throw string("Spring dim1 outside its input's columns");
        if(pbc && !(box_len>0.f)) throw string("Spring with pbc needs a positive box_len");
        traverse_dset<1,int>  (grp, "id",           [&](size_t i, int   x) {
                if(x<0 || x>=pos.n_elem) throw string("Spring id outside its input");
                p[i].id = x;});
        traverse_dset<1,float>(grp, "equil_dist",   [&](size_t i, float x) {p[i].equil_dist = x;});
        traverse_dset<1,float>(grp, "spring_const", [&](size_t i, float x) {p[i].spring_const = x;});
    }

    virtual void compute_value(ComputeMode mode) {
        Timer timer(string("pos_spring_1d"));
        VecArray posc = pos.output;
        VecArray pos_sens = pos.sens;
        float* pot = mode==PotentialAndDerivMode ? &potential : nullptr;
        if(pot) *pot = 0.f;
        for(int nt=0; nt<n_elem; ++nt) {
            auto& p = params[nt];
            float dist   = posc(dim1, p.id);
	    float excess = dist-p.equil_dist;
	    float sqr_excess = sqr(excess);

	    if (excess == 0.f) continue;

	    if (pbc) {
                float excess1 = dist-p.equil_dist-box_len;
                float excess2 = dist-p.equil_dist+box_len;
	        float sqr_excess1 = sqr(excess1);
	        float sqr_excess2 = sqr(excess2);
		if (sqr_excess1 < sqr_excess) {
                    sqr_excess = sqr_excess1;
                    excess     = excess1;
		}
		if (sqr_excess2 < sqr_excess) {
		    sqr_excess = sqr_excess2;
                    excess     = excess2;
		}
	    }

            if(pot) *pot         += 0.5f * p.spring_const * sqr_excess;
            pos_sens(dim1, p.id) +=        p.spring_const * excess;
        }
    }

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) {
        auto param = [&](int ns) -> const vector<Params>& {return static_cast<Spring&>(*systems[ns]).params;};
        auto field = [&](float Params::* f) {return g.concat<float>([&](int ns) {
            vector<float> r; for(auto& p: param(ns)) r.push_back(p.*f); return r;});};
        return device_spring(g.potential_of(*this), g.coord(pos), dim1, pbc, box_len,
                g.offset_index(pos, [&](int ns) {vector<int> r; for(auto& p: param(ns)) r.push_back(p.id); return r;}),
                field(&Params::equil_dist), field(&Params::spring_const),
                g.concat<int>([&](int ns) {return vector<int>(param(ns).size(), ns);}));
    }
};
static RegisterNodeType<Spring,1> spring_node("Spring");

struct WallSpring : public PotentialNode
{
    struct Params {
        index_t id;
        float equil_dist;
        float spring_const;
	int wall_type;
    };

    int n_elem;
    CoordNode& pos;
    vector<Params> params;
    int dim1;

    WallSpring(hid_t grp, CoordNode& pos_):
        PotentialNode(),
        n_elem(get_dset_size(1, grp, "id")[0]), 
	pos(pos_), 
	params(n_elem),
        dim1( read_attribute<int>(grp, ".", "dim1") )
    {
        check_size(grp, "equil_dist",   n_elem);
        check_size(grp, "spring_const", n_elem);
        check_size(grp, "wall_type",    n_elem);

        auto& p = params;
        if(dim1<0 || dim1>=pos.elem_width) throw string("WallSpring dim1 outside its input's columns");
        traverse_dset<1,int>  (grp, "id",           [&](size_t i, int   x) {
                if(x<0 || x>=pos.n_elem) throw string("WallSpring id outside its input");
                p[i].id = x;});
        traverse_dset<1,float>(grp, "equil_dist",   [&](size_t i, float x) {p[i].equil_dist = x;});
        traverse_dset<1,float>(grp, "spring_const", [&](size_t i, float x) {p[i].spring_const = x;});
        traverse_dset<1,int>  (grp, "wall_type",    [&](size_t i, int   x) {
                if(x!=0 && x!=1) throw string("WallSpring wall_type must be 0 (lower wall) or 1 (upper wall)");
                p[i].wall_type = x;});
    }

    virtual void compute_value(ComputeMode mode) {
        Timer timer(string("pos_spring_1d"));
        VecArray posc = pos.output;
        VecArray pos_sens = pos.sens;
        float* pot = mode==PotentialAndDerivMode ? &potential : nullptr;
        if(pot) *pot = 0.f;
        for(int nt=0; nt<n_elem; ++nt) {
            auto& p = params[nt];
            float dist   = posc(dim1, p.id);
	    float excess = dist-p.equil_dist;
            if (p.wall_type==0 and excess>=0.f) 
                excess = 0.f;
	    else if (p.wall_type==1 and excess <= 0.f) 
                excess = 0.f;

	    if (excess != 0.f) {
                if(pot) *pot         += 0.5f*p.spring_const*sqr(excess);
                pos_sens(dim1, p.id) += p.spring_const*excess;
	    }
        }
    }

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) {
        auto node = [&](int ns) -> const WallSpring& {return static_cast<WallSpring&>(*systems[ns]);};
        for(int ns=1; ns<int(systems.size()); ++ns)
            if(node(ns).dim1 != dim1) throw string("WallSpring dim1 differs between systems");
        auto field = [&](float Params::* f) {return g.concat<float>([&](int ns) {
            vector<float> r; for(auto& p: node(ns).params) r.push_back(p.*f); return r;});};
        return device_wall_spring(g.potential_of(*this), g.coord(pos), dim1,
                g.offset_index(pos, [&](int ns) {vector<int> r; for(auto& p: node(ns).params) r.push_back(p.id); return r;}),
                field(&Params::equil_dist), field(&Params::spring_const),
                g.concat<int>([&](int ns) {vector<int> r; for(auto& p: node(ns).params) r.push_back(p.wall_type); return r;}),
                g.concat<int>([&](int ns) {return vector<int>(node(ns).params.size(), ns);}));
    }
};
static RegisterNodeType<WallSpring,1> wall1_node("WallSpring");
