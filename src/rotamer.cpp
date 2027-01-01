#include "bead_interaction.h"
#include "cg_pair_interaction.h"
#include "interaction_graph.h"
#include <vector>
#include <string>
#include "h5_support.h"
#include <algorithm>
#include "deriv_engine.h"
#include <memory>
#include "state_logger.h"
#include <tuple>
#include <set>
#include <unordered_map>
#include "Float4.h"
#include <functional>
#include "device_nodes.h"

using namespace std;
using namespace h5;

constexpr static int UPPER_ROT = 7;  // 1 more than the most possible rotamers (handle 0)

inline float max_keep_nan(float a, float b) {return (a>b || std::isnan(a)) ? a : b;}

template <int N_Float4>
Vec<N_Float4,Float4> read4vec(float* address, Alignment align=Alignment::aligned) {
    Vec<N_Float4,Float4> ret;
    #pragma unroll
    for(int i=0; i<N_Float4; ++i) ret[i] = Float4(address+4*i,align);
    return ret;
}

template <int N_Float4>
Vec<N_Float4,Float4> store4vec(float* address, const Vec<N_Float4,Float4>& a, Alignment align=Alignment::aligned) {
    #pragma unroll
    for(int i=0; i<N_Float4; ++i) a[i].store(address+4*i,align);
    return a;
}


template <int D1, int D2>
struct PaddedMatrix {
    static constexpr int w1=(D1+3)/4;
    static constexpr int w2=(D2+3)/4;

    // I am having some weird type errors that I don't understand related to
    //   things like v[0].broadcast<0>() that do not correctly interpret as a method call.
    // This function will fix that will fix them, but I do not know why it is necessary.
    // C++ can be humbling some times.  I am sure that my mental block is something silly.
    template<int i_bcast>
    static Float4 bcast(const Float4& v) {return v.broadcast<i_bcast>();}

    Float4 row[D1][w2];

    PaddedMatrix(float* address) {
        for(int nr=0; nr<D1; ++nr)
            for(int i2=0; i2<w2; ++i2)
                row[nr][i2] = Float4(address + nr*4*w2 + 4*i2);
    }

    Vec<w1,Float4> apply_left(const Vec<w2,Float4>& v) {
        Vec<w1,Float4> z;
        if(D1==3 && D2==3) {
            z[0] = dp<1,0,0,0, 1,1,1,0>(row[0][0],v[0]) |
                   dp<0,1,0,0, 1,1,1,0>(row[1][0],v[0]) | 
                   dp<0,0,1,0, 1,1,1,0>(row[2][0],v[0]);
        } else if(D1==3 && D2==6) {
            auto a = dp<1,0,0,0, 1,1,1,1>(row[0][0],v[0]) | 
                     dp<0,1,0,0, 1,1,1,1>(row[1][0],v[0]) | 
                     dp<0,0,1,0, 1,1,1,1>(row[2][0],v[0]);

            auto b = dp<1,0,0,0, 1,1,0,0>(row[0][1],v[1]) | 
                     dp<0,1,0,0, 1,1,0,0>(row[1][1],v[1]) | 
                     dp<0,0,1,0, 1,1,0,0>(row[2][1],v[1]);
            z[0] = a+b;
        } else if(D1==6 && D2==6) {
            auto a1 = dp<1,0,0,0, 1,1,1,1>(row[0][0],v[0]) | 
                      dp<0,1,0,0, 1,1,1,1>(row[1][0],v[0]) | 
                      dp<0,0,1,0, 1,1,1,1>(row[2][0],v[0]) |
                      dp<0,0,0,1, 1,1,1,1>(row[3][0],v[0]);
            auto a2 = dp<1,0,0,0, 1,1,1,1>(row[4][0],v[0]) | 
                      dp<0,1,0,0, 1,1,1,1>(row[5][0],v[0]);

            auto b1 = dp<1,0,0,0, 1,1,0,0>(row[0][1],v[1]) | 
                      dp<0,1,0,0, 1,1,0,0>(row[1][1],v[1]) | 
                      dp<0,0,1,0, 1,1,0,0>(row[2][1],v[1]) |
                      dp<0,0,0,1, 1,1,0,0>(row[3][1],v[1]);
            auto b2 = dp<1,0,0,0, 1,1,0,0>(row[4][1],v[1]) | 
                      dp<0,1,0,0, 1,1,0,0>(row[5][1],v[1]);

            z[0] = a1+b1;
            z[1] = a2+b2;
        }
        return z;
    }

    Vec<w2,Float4> apply_right(const Vec<w1,Float4>& v) {
        Vec<w2,Float4> z;
        if(D1==3 && D2==3) {
            auto tmp0 =       bcast<0>(v[0])*row[0][0];
            auto tmp1 = fmadd(bcast<1>(v[0]),row[1][0], tmp0);
            auto tmp2 = fmadd(bcast<2>(v[0]),row[2][0], tmp1);
            z[0] = tmp2;
        } else if(D1==3 && D2==6) {
            // input in length 3 and output is length 6
            auto tmp0a =       bcast<0>(v[0])*row[0][0];
            auto tmp1a = fmadd(bcast<1>(v[0]),row[1][0], tmp0a);
            auto tmp2a = fmadd(bcast<2>(v[0]),row[2][0], tmp1a);
            auto tmp0b =       bcast<0>(v[0])*row[0][1];
            auto tmp1b = fmadd(bcast<1>(v[0]),row[1][1], tmp0b);
            auto tmp2b = fmadd(bcast<2>(v[0]),row[2][1], tmp1b);
            z[0] = tmp2a;
            z[1] = tmp2b;
        } else if(D1==6 && D2==6) {
            // FIXME I could tree out the additions to expose more instruction parallelism
            auto tmp0a =       bcast<0>(v[0])*row[0][0];
            auto tmp1a = fmadd(bcast<1>(v[0]),row[1][0], tmp0a);
            auto tmp2a = fmadd(bcast<2>(v[0]),row[2][0], tmp1a);
            auto tmp3a = fmadd(bcast<3>(v[0]),row[3][0], tmp2a);
            auto tmp4a = fmadd(bcast<0>(v[1]),row[4][0], tmp3a);
            auto tmp5a = fmadd(bcast<1>(v[1]),row[5][0], tmp4a);

            auto tmp0b =       bcast<0>(v[0])*row[0][1];
            auto tmp1b = fmadd(bcast<1>(v[0]),row[1][1], tmp0b);
            auto tmp2b = fmadd(bcast<2>(v[0]),row[2][1], tmp1b);
            auto tmp3b = fmadd(bcast<3>(v[0]),row[3][1], tmp2b);
            auto tmp4b = fmadd(bcast<0>(v[1]),row[4][1], tmp3b);
            auto tmp5b = fmadd(bcast<1>(v[1]),row[5][1], tmp4b);

            z[0] = tmp5a;
            z[1] = tmp5b;
        }
        return z;
    }
};


struct EdgeLocator {
    protected:
        int data_size;   // 2*max_partners, must be divisible by 8
        unique_ptr<int32_t[]> locs;

        void resize(int new_data_size) {
            auto new_locs = unique_ptr<int32_t[]>(new_aligned<int32_t>(n_elem1*new_data_size,4));

            int copy_size = min(data_size, new_data_size);
            for(int ne=0; ne<n_elem1; ++ne) {
                for(int i=0; i<new_data_size; ++i)
                    new_locs  [ne*new_data_size + i] = i<copy_size 
                        ? locs[ne*    data_size + i]
                        : -1;  // -1 indicates no partner
            }

            data_size = new_data_size;
            locs = std::move(new_locs);
        }

    public:
        int32_t n_edge;
        int     n_elem1;

        EdgeLocator(int n_elem1_):
            data_size(0),
            locs(),
            n_elem1(n_elem1_)
        {
            resize(40);
            clear();
        }

        void clear() {
            fill_n(locs.get(), n_elem1*data_size, -1u);
            n_edge = 0u;
        }

        bool find_or_insert(int32_t &result, int32_t i1, int32_t i2) {
            // return value is true if the result was an insert
            int* partner_array = locs + int(i1*data_size);
            auto constant_i2   = Int4(i2);
            auto constant_umax = Int4(-1);

            for(int j=0; j<data_size; j+=8) {
                // first 4 entries are i2 values and second 4 entries are hash locations
                auto candidate_i2 = Int4(partner_array+j);
                auto hits = (constant_i2==candidate_i2);
                if(hits.any()) {
                    // There can be at most one hit
                    auto hit_loc = Int4(partner_array+j+4) & hits;
                    // we have a vector where the only nonzero entry is the hit, so the sum will move it to the 
                    // front
                    result = hit_loc.sum_in_all_entries().x();
                    return false;
                }

                int end_of_array = (constant_umax == candidate_i2).movemask();
                if(end_of_array) {
                    // first entry is number of 3 minus 
                    const int offset = 4-popcnt_nibble(end_of_array);
                    partner_array[j  +offset] = i2;
                    partner_array[j+4+offset] = n_edge++;
                    result = partner_array[j+4+offset];
                    return true;
                }
            }
            // if we reach the end, we need to grow the table to accommodate the entry
            // then we might as well just search again (even though we know where it will be
            resize(2*data_size);
            return find_or_insert(result, i1,i2);
        }
};


//! A residue's rotamer probabilities, beliefs and messages, in probabilities or in their logarithms.
//!
//! `LOG` is the bead kernel's `log_domain`.  In the linear representation, which ff2.1 and ff3.0 use, `prob`
//! holds `exp(offset - energy)`, a belief is a product of probabilities scaled so its largest entry is 1, and
//! a marginal is a belief divided by its sum, written back over the belief.  In the logarithmic one `prob`
//! holds `offset - energy` itself, a belief is a sum shifted so its largest entry is 0, and the marginal is
//! `exp(belief - logsumexp(belief))` in its own array, since the shifted belief is still needed for the
//! entropy.  `marginal_at` reads whichever of the two a marginal lives in.
//!
//! CG-DM needs the second because its repulsive core reaches 1,243 E_up (`upside4/findings.md` 4.20): at the
//! 87 E_up spread ubiquitin's native basin already carries, every entry of a linear float32 message is zero
//! and the belief it multiplies has nothing left to normalize (`upside4/findings.md` 4.24, 4.25, 4.26).
template <bool LOG>
struct NodeHolder {
    const int n_rot;
    const int n_elem;

    VecArrayStorage prob;

    VecArrayStorage cur_belief;
    VecArrayStorage old_belief;
    VecArrayStorage marginal;

    unique_ptr<float[]> energy_offset;

    NodeHolder(int n_rot_, int n_elem_):
        n_rot(n_rot_),
        n_elem(n_elem_),
        prob         (n_rot,n_elem),
        cur_belief   (n_rot,n_elem),
        old_belief   (n_rot,n_elem),
        marginal     (LOG ? n_rot_ : 1, LOG ? n_elem_ : 1),

        energy_offset(new_aligned<float>(n_elem,4))
        {
            fill(cur_belief, LOG ? 0.f : 1.f);
            fill(old_belief, LOG ? 0.f : 1.f);
            reset();
        }

    void reset() { fill(prob, 0.f); } // prob array initially contains energy
    void swap_beliefs() { swap(cur_belief, old_belief); }

    void convert_energy_to_prob() {
        // prob array should initially contain energy
        // prob array is not normalized at the end (one of the entries will be 1., or 0. in logarithms),
        //   but should be sanely scaled to resist underflow/overflow
        for(int ne: range(n_elem)) {
            auto e_offset = prob(0,ne);
            for(int d=1; d<n_rot; ++d)
                e_offset = min(e_offset, prob(d,ne));

            if(LOG) for(int d=0; d<n_rot; ++d) prob(d,ne) =      e_offset-prob(d,ne);
            else    for(int d=0; d<n_rot; ++d) prob(d,ne) = expf(e_offset-prob(d,ne));

            energy_offset[ne] = e_offset;
        }
    }

    template <int N_ROT>
        void standardize_belief_update(float damping) {
            if(damping != 0.f) {
                for(int ne: range(n_elem)) {
                    auto b = load_vec<N_ROT>(cur_belief, ne);
                    if(LOG) {
                        float mx = max(b);
                        auto o = load_vec<N_ROT>(old_belief, ne);
                        for(int d: range(N_ROT)) b[d] = (1.f-damping)*(b[d]-mx) + damping*o[d];
                    } else {
                        b = (1.f-damping)*rcp(max(b))*b + damping*load_vec<N_ROT>(old_belief, ne);
                    }
                    store_vec(cur_belief, ne, b);
                }
            } else {  // zero damping should not keep any info, even NaN from previous iteration
                for(int ne: range(n_elem)) {
                    auto b = load_vec<N_ROT>(cur_belief, ne);
                    if(LOG) {
                        float mx = max(b);
                        for(int d: range(N_ROT)) b[d] -= mx;
                    } else {
                        b = rcp(max(b))*b;
                    }
                    store_vec(cur_belief, ne, b);
                }
            }
        }

    float max_deviation() {
        // a NaN difference is kept, so that a NaN belief reaches the stop test (std::max would drop it)
        float dev = 0.f;
        for(int d: range(n_rot)) 
            for(int nn: range(n_elem)) 
                dev = max_keep_nan(fabsf(cur_belief(d,nn)-old_belief(d,nn)), dev);
        return dev;
    }

    template<int N_ROT>
        void calculate_marginals() {
            for(int nn: range(n_elem)) {
                auto b = load_vec<N_ROT>(cur_belief,nn);
                if(LOG) {
                    float mx = max(b);
                    float sm = 0.f;
                    for(int d: range(N_ROT)) sm += expf(b[d]-mx);
                    float lse = mx + logf(sm);
                    for(int d: range(N_ROT)) {b[d] -= lse; marginal(d,nn) = expf(b[d]);}
                    store_vec(cur_belief,nn, b);
                } else {
                    store_vec(cur_belief,nn, b*rcp(sum(b)));
                }
            }
        }

    float marginal_at(int d, int ne) const { return LOG ? marginal(d,ne) : cur_belief(d,ne); }

    template <int N_ROT>
        float node_free_energy(int nn) {
            if(LOG) {
                float en = energy_offset[nn];
                for(int no: range(N_ROT)) {
                    float q = marginal(no,nn);
                    if(q != 0.f) en += q * (cur_belief(no,nn) - prob(no,nn));
                }
                return en;
            }
            auto b = load_vec<N_ROT>(cur_belief,nn);
            b *= rcp(sum(b));
            auto pr = load_vec<N_ROT>(prob,nn);

            float en = energy_offset[nn];
            // free energy is average energy - entropy
            for(int no: range(N_ROT)) en += b[no] * logf((1e-30f+b[no])*rcp(1e-30f+pr[no]));
            return en;
        }

    // add to split the potential and entropy
    template <int N_ROT, int EType>
        float node_entropy(int nn) {
            if(LOG) {
                float en = 0.f;
                if (EType == 0) {
                    en = energy_offset[nn];
                    for(int no: range(N_ROT)) {float q = marginal(no,nn); if(q != 0.f) en -= q * prob(no,nn);}
                } else {
                    for(int no: range(N_ROT)) {float q = marginal(no,nn); if(q != 0.f) en += q * cur_belief(no,nn);}
                }
                return en;
            }
            auto b = load_vec<N_ROT>(cur_belief,nn);
            b *= rcp(sum(b));
            auto pr = load_vec<N_ROT>(prob,nn);

            float en = 0;
            if (EType == 0) {
                // average energy
                en = energy_offset[nn];
                for(int no: range(N_ROT)) en -= b[no] * logf( 1e-30f+pr[no] );
            }
            else {
                // entropy
                for(int no: range(N_ROT)) en += b[no] * logf( 1e-30f+b[no] );
            }
            return en;
        }
};

constexpr static int simd_width = 4;

template <bool LOG>
struct EdgeHolder {
    public:
        int n_rot1, n_rot2;  // should have rot1 < rot2
        NodeHolder<LOG> &nodes1;
        NodeHolder<LOG> &nodes2;

    public:
        struct EdgeLoc {int edge_num, dim, ne;};

        VecArrayStorage prob;
        VecArrayStorage cur_belief;
        VecArrayStorage old_belief;
        VecArrayStorage marginal;
        VecArrayStorage log_marginal;
        unique_ptr<float[]> energy_offset;

        unique_ptr<int[]> edge_indices1;
        unique_ptr<int[]> edge_indices2;
        // unordered_map<unsigned,unsigned> nodes_to_edge;
        EdgeLocator nodes_to_edge;
        vector<EdgeLoc> edge_loc;

        EdgeHolder(NodeHolder<LOG> &nodes1_, NodeHolder<LOG> &nodes2_, int max_n_edge):
            n_rot1(nodes1_.n_rot), n_rot2(nodes2_.n_rot),
            nodes1(nodes1_), nodes2(nodes2_),
            prob      (n_rot1*ru(n_rot2),     max_n_edge+3),
            cur_belief(ru(n_rot1)+ru(n_rot2), max_n_edge+3),
            old_belief(ru(n_rot1)+ru(n_rot2), max_n_edge+3),
            marginal(n_rot1*n_rot2,           max_n_edge+3), // the +1 ensures we can write past the end
            log_marginal(LOG ? n_rot1*n_rot2 : 1, LOG ? max_n_edge+3 : 1),

            energy_offset(new_aligned<float>(max_n_edge+3,4)),

            edge_indices1(new_aligned<int>(max_n_edge,simd_width)),
            edge_indices2(new_aligned<int>(max_n_edge,simd_width)),

            nodes_to_edge(nodes1.n_elem)
        {

            edge_loc.reserve(n_rot1*n_rot2*max_n_edge);
            // never updated for edges with a 1-rotamer node, whose marginal is then 1
            fill(cur_belief, LOG ? 0.f : 1.f);
            fill(old_belief, 0.f);
            fill_n(edge_indices1, round_up(max_n_edge,simd_width), 0);
            fill_n(edge_indices2, round_up(max_n_edge,simd_width), 0);
            nodes_to_edge.n_edge = max_n_edge;
            reset();
        }

        void reset() {
            // reset the energies we wrote over (prob array initially contains energy)
            for(int idx=0; idx<nodes_to_edge.n_edge; ++idx)
                for(int i: range(n_rot1)) 
                    for(int j: range(n_rot2)) 
                        prob(i*ru(n_rot2)+j,idx) = 0.f;

            nodes_to_edge.clear();
            edge_loc.clear();
        }
        void swap_beliefs() { swap(cur_belief, old_belief); }

        void add_to_edge(
                int ne, float energy,
                unsigned id1, unsigned rot1, 
                unsigned id2, unsigned rot2) {
            int32_t idx;
            if(nodes_to_edge.find_or_insert(idx,id1,id2)){
                edge_indices1[idx] = id1;
                edge_indices2[idx] = id2;
            }

            int j = rot1*ru(n_rot2)+rot2;
            prob(j, idx) += energy;
            edge_loc.emplace_back(EdgeLoc{ne, int(rot1*n_rot2+rot2), int(idx)});
        }

        void move_edge_energy_to_node2() {
            // FIXME assert n_rot1 == 1
            // must be called before the node energies are converted to probabilities
            VecArray e = nodes2.prob;
            for(int ne: range(nodes_to_edge.n_edge)) {
                int nr = edge_indices2[ne];
                for(int no: range(n_rot2)) e(no,nr) += prob(no,ne);
            }
        }

        void convert_energy_to_prob() {
            // same scaling as NodeHolder::convert_energy_to_prob; the largest entry of each edge is 1.
            for(int ne: range(nodes_to_edge.n_edge)) {
                float e_offset = prob(0,ne);
                for(int i: range(n_rot1))
                    for(int j: range(n_rot2))
                        e_offset = min(e_offset, prob(i*ru(n_rot2)+j,ne));

                for(int i: range(n_rot1))
                    for(int j: range(n_rot2))
                        prob(i*ru(n_rot2)+j,ne) = LOG ? e_offset-prob(i*ru(n_rot2)+j,ne)
                                                  : expf(e_offset-prob(i*ru(n_rot2)+j,ne));

                energy_offset[ne] = e_offset;
            }
        }

        template <int N_ROT1, int N_ROT2>
        void initialize_messages() {
            const int w1 = ru(N_ROT1), ws = w1 + ru(N_ROT2);
            const float one = LOG ? 0.f : 1.f;
            for(int ne: range(nodes_to_edge.n_edge))
                for(int d: range(ws))
                    old_belief(d,ne) = (d<N_ROT1 || (w1<=d && d<w1+N_ROT2)) ? one : 0.f;
        }

        template<int N_ROT1, int N_ROT2>
        void calculate_log_marginals() {
            const int o2 = ru(N_ROT1);
            for(int ne: range(nodes_to_edge.n_edge)) {
                // the cavity of each node, its log-marginal without this edge's own log-message; an additive
                // constant in either cancels in the normalization below, so their shifts do not enter
                float c1[N_ROT1], c2[N_ROT2];
                for(int i: range(N_ROT1)) c1[i] = nodes1.cur_belief(i,edge_indices1[ne]) - cur_belief(i,   ne);
                for(int j: range(N_ROT2)) c2[j] = nodes2.cur_belief(j,edge_indices2[ne]) - cur_belief(o2+j,ne);

                float l[N_ROT1*N_ROT2];
                for(int i: range(N_ROT1))
                    for(int j: range(N_ROT2)) l[i*N_ROT2+j] = prob(i*ru(N_ROT2)+j,ne) + c1[i] + c2[j];
                float mx = l[0];
                for(int k: range(1,N_ROT1*N_ROT2)) mx = max_keep_nan(l[k], mx);
                float sm = 0.f;
                for(int k: range(N_ROT1*N_ROT2)) sm += expf(l[k]-mx);
                float lse = mx + logf(sm);
                for(int k: range(N_ROT1*N_ROT2)) {
                    log_marginal(k,ne) = l[k] - lse;
                    marginal(k,ne) = expf(l[k] - lse);
                }
            }
        }

        template<int N_ROT1, int N_ROT2>
        void calculate_marginals() {
            if(LOG) {calculate_log_marginals<N_ROT1,N_ROT2>(); return;}
            // FIXME ASSERT(n_rot1 == N_ROT1)
            // FIXME ASSERT(n_rot2 == N_ROT2)  // kind of clunky but should improve performance by loop unrolling

            for(int ne: range(nodes_to_edge.n_edge)) {
                auto b1 = load_vec<N_ROT1>(nodes1.cur_belief, edge_indices1[ne]);
                auto b2 = load_vec<N_ROT2>(nodes2.cur_belief, edge_indices2[ne]);

                // correct for self interaction
                auto b = load_vec<ru(N_ROT1)+ru(N_ROT2)>(cur_belief, ne);
                auto bc1 = b1 * vec_rcp(1e-30f + extract<0,         N_ROT1>           (b));
                auto bc2 = b2 * vec_rcp(1e-30f + extract<ru(N_ROT1),ru(N_ROT1)+N_ROT2>(b));

                auto p = load_vec<N_ROT1*ru(N_ROT2)>(prob, ne);
                Vec<N_ROT1*N_ROT2> marg;

                for(int no1: range(N_ROT1))
                    for(int no2: range(N_ROT2))
                        marg[no1*N_ROT2+no2] = p[no1*ru(N_ROT2)+no2]*bc1[no1]*bc2[no2];
                marg *= rcp(sum(marg));

                store_vec(marginal, ne, marg);
            }
        }

        template<int N_ROT1, int N_ROT2>
        float edge_free_energy(int ne) {
            if(LOG) {
                // q (log q - log p - log q1 - log q2), every logarithm carried rather than taken; a rotamer
                // pair of probability exactly zero contributes exactly zero, the limit of q log q
                float en = energy_offset[ne];
                for(int no1: range(N_ROT1))
                    for(int no2: range(N_ROT2)) {
                        float q = marginal(no1*N_ROT2+no2, ne);
                        if(q != 0.f)
                            en += q * (log_marginal(no1*N_ROT2+no2, ne) - prob(no1*ru(N_ROT2)+no2, ne)
                                       - nodes1.cur_belief(no1,edge_indices1[ne])
                                       - nodes2.cur_belief(no2,edge_indices2[ne]));
                    }
                return en;
            }
            auto b1 = load_vec<N_ROT1>(nodes1.cur_belief, edge_indices1[ne]);  // really marginal
            auto b2 = load_vec<N_ROT2>(nodes2.cur_belief, edge_indices2[ne]);

            auto p  = load_vec<N_ROT1*   N_ROT2 >(marginal, ne);
            auto pr = load_vec<N_ROT1*ru(N_ROT2)>(prob, ne);

            float en = energy_offset[ne];
            for(int no1: range(N_ROT1)) {
                for(int no2: range(N_ROT2)) {
                    int i = no1*N_ROT2 + no2;
                    // this is the average potential energy plus the mutual information,
                    // which is what I want for calculating the overall energy
                    // the 1e-30f prevents NaN if some probabilities are exactly 0
                    en += p[i] * logf((1e-30f+p[i]) * rcp(1e-30f+pr[no1*ru(N_ROT2)+no2]*b1[no1]*b2[no2]));
                }
            }

            return en;
        }

        // add to split the potential and entropy
        template<int N_ROT1, int N_ROT2, int EType>
        float edge_entropy(int ne) {
            if(LOG) {
                float en = (EType == 0) ? energy_offset[ne] : 0.f;
                for(int no1: range(N_ROT1))
                    for(int no2: range(N_ROT2)) {
                        float q = marginal(no1*N_ROT2+no2, ne);
                        if(q == 0.f) continue;
                        if (EType == 0) en -= q * prob(no1*ru(N_ROT2)+no2, ne);
                        else            en += q * (log_marginal(no1*N_ROT2+no2, ne)
                                                   - nodes1.cur_belief(no1,edge_indices1[ne])
                                                   - nodes2.cur_belief(no2,edge_indices2[ne]));
                    }
                return en;
            }
            auto b1 = load_vec<N_ROT1>(nodes1.cur_belief, edge_indices1[ne]);  // really marginal
            auto b2 = load_vec<N_ROT2>(nodes2.cur_belief, edge_indices2[ne]);

            auto p  = load_vec<N_ROT1*   N_ROT2 >(marginal, ne);
            auto pr = load_vec<N_ROT1*ru(N_ROT2)>(prob, ne);

            float en = (EType == 0) ? energy_offset[ne] : 0.f;
            for(int no1: range(N_ROT1)) {
                for(int no2: range(N_ROT2)) {
                    int i = no1*N_ROT2 + no2;
                    if (EType == 0) {
                        // average potential energy
                        en -= p[i] * logf( 1e-30f+pr[no1*ru(N_ROT2)+no2] );
                    }
                    else {
                        // the mutual information
                        en += p[i] * logf( (1e-30f+p[i]) * rcp(1e-30f+b1[no1]*b2[no2]) );
                    }
                }
            }

            return en;
        }


        //! \brief One sweep of belief propagation on logarithms
        //!
        //! The same messages as `update_beliefs`, with every product a sum and every sum a `logsumexp`
        //! shifted by its own largest term.  The shift is taken **per row** of the rotamer-pair matrix, not
        //! once for the whole edge: a row's message entry is then the logarithm of a sum whose largest term
        //! is 1, so it is finite for every rotamer and no rotamer can be lost the way a linear message loses
        //! one when its whole row falls below the smallest float32 (`upside4/findings.md` 4.24).
        //!
        //! Each message and each belief is shifted so its largest entry is 0.  Those shifts are a gauge: a
        //! cavity subtracts a message that the next `logsumexp` re-shifts, and the marginals normalize, so
        //! the fixed point is the linear solver's and only the representation differs.
        template <int N_ROT1, int N_ROT2>
            void update_log_beliefs() {
                const int o2 = ru(N_ROT1);   // where a message's second half starts
                const int n_edge = nodes_to_edge.n_edge;

                for(int ne=0; ne<n_edge; ++ne) {
                    const int i1 = edge_indices1[ne], i2 = edge_indices2[ne];

                    // the cavity each node sends this edge: its belief without this edge's own message
                    float v1[N_ROT1], v2[N_ROT2];
                    for(int i: range(N_ROT1)) v1[i] = nodes1.old_belief(i,i1) - old_belief(i,   ne);
                    for(int j: range(N_ROT2)) v2[j] = nodes2.old_belief(j,i2) - old_belief(o2+j,ne);

                    float m1[N_ROT1], m2[N_ROT2];
                    for(int i: range(N_ROT1)) {
                        float t[N_ROT2];
                        for(int j: range(N_ROT2)) t[j] = prob(i*ru(N_ROT2)+j,ne) + v2[j];
                        float mx = t[0];
                        for(int j: range(1,N_ROT2)) mx = max_keep_nan(t[j], mx);
                        float sm = 0.f;
                        for(int j: range(N_ROT2)) sm += expf(t[j]-mx);
                        m1[i] = mx + logf(sm);
                    }
                    for(int j: range(N_ROT2)) {
                        float t[N_ROT1];
                        for(int i: range(N_ROT1)) t[i] = prob(i*ru(N_ROT2)+j,ne) + v1[i];
                        float mx = t[0];
                        for(int i: range(1,N_ROT1)) mx = max_keep_nan(t[i], mx);
                        float sm = 0.f;
                        for(int i: range(N_ROT1)) sm += expf(t[i]-mx);
                        m2[j] = mx + logf(sm);
                    }

                    // each message to a largest entry of 0, as the linear sweep scales each to unit L1 norm
                    float mx1 = m1[0], mx2 = m2[0];
                    for(int i: range(1,N_ROT1)) mx1 = max_keep_nan(m1[i], mx1);
                    for(int j: range(1,N_ROT2)) mx2 = max_keep_nan(m2[j], mx2);
                    for(int i: range(N_ROT1)) cur_belief(i,   ne) = m1[i] -= mx1;
                    for(int j: range(N_ROT2)) cur_belief(o2+j,ne) = m2[j] -= mx2;

                    // the belief takes this message and is shifted back, so a long chain of them cannot
                    // drift out of the precision a float has left
                    float b1[N_ROT1], b2[N_ROT2];
                    for(int i: range(N_ROT1)) b1[i] = nodes1.cur_belief(i,i1) + m1[i];
                    for(int j: range(N_ROT2)) b2[j] = nodes2.cur_belief(j,i2) + m2[j];
                    float bx1 = b1[0], bx2 = b2[0];
                    for(int i: range(1,N_ROT1)) bx1 = max_keep_nan(b1[i], bx1);
                    for(int j: range(1,N_ROT2)) bx2 = max_keep_nan(b2[j], bx2);
                    for(int i: range(N_ROT1)) nodes1.cur_belief(i,i1) = b1[i] - bx1;
                    for(int j: range(N_ROT2)) nodes2.cur_belief(j,i2) = b2[j] - bx2;
                }
            }

        template <int N_ROT1, int N_ROT2>
            void update_beliefs() {
                if(LOG) {update_log_beliefs<N_ROT1,N_ROT2>(); return;}
                constexpr const int w1 = (N_ROT1+3)/4;
                constexpr const int w2 = (N_ROT2+3)/4;
                constexpr const int ws = w1+w2;
                // horizontal SIMD implementation of update_beliefs for N_ROT1==N_ROT2==3

                float* vec_old_node_belief1 = nodes1.old_belief.x.get();
                float* vec_cur_node_belief1 = nodes1.cur_belief.x.get();

                float* vec_old_node_belief2 = nodes2.old_belief.x.get();
                float* vec_cur_node_belief2 = nodes2.cur_belief.x.get();

                int n_edge = nodes_to_edge.n_edge;

                for(int ne=0; ne<n_edge; ++ne) {
                    int i1 = edge_indices1[ne]*4*w1;
                    int i2 = edge_indices2[ne]*4*w2;

                    auto old_edge_belief1 = read4vec<w1>(old_belief.x + ne*4*ws + 0);
                    auto old_edge_belief2 = read4vec<w2>(old_belief.x + ne*4*ws + 4*w1);

                    auto old_node_belief1 = read4vec<w1>(vec_old_node_belief1 + i1);
                    auto old_node_belief2 = read4vec<w2>(vec_old_node_belief2 + i2);

                    auto v1 = old_node_belief1 * vec_rcp(Float4(1e-30f) + old_edge_belief1);
                    auto v2 = old_node_belief2 * vec_rcp(Float4(1e-30f) + old_edge_belief2);

                    // load the edge probability matrix
                    auto eprob = PaddedMatrix<N_ROT1,N_ROT2>(prob.x + ne*N_ROT1*4*w2);
                    auto cur_edge_belief1 = eprob.apply_left (v2);
                    auto cur_edge_belief2 = eprob.apply_right(v1);

                    auto cur_node_belief1 = cur_edge_belief1 * read4vec<w1>(vec_cur_node_belief1 + i1);
                    auto cur_node_belief2 = cur_edge_belief2 * read4vec<w2>(vec_cur_node_belief2 + i2);
                    
                    // node normalization is needed for avoid NaN
                    // FIXME investigate edge scalings that could obviate this
                    // FIXME investigate scaling the edges only every N somethings to reduce expense
                    cur_node_belief1 *= rcp(sum(cur_node_belief1).sum_in_all_entries());
                    cur_node_belief2 *= rcp(sum(cur_node_belief2).sum_in_all_entries());

                    store4vec<w1>(cur_belief.x + ne*4*ws + 0,    cur_edge_belief1);
                    store4vec<w2>(cur_belief.x + ne*4*ws + 4*w1, cur_edge_belief2);
                    store4vec<w1>(vec_cur_node_belief1 + i1,     cur_node_belief1);
                    store4vec<w2>(vec_cur_node_belief2 + i2,     cur_node_belief2);
                }

                // Perform edge normalization for all edges
                // We could perform it in the loop above, but it would insert a long dependency chain in the 
                // middle of the algorithm.  The hope is that the processor will expose much more instruction
                // parallelism in this loop.  The loop process 2 edges at a time to fully utilize the horizontal
                // adds.
                for(int ne=0; ne<n_edge; ne+=2) {
                    auto cb11 = read4vec<w1>(cur_belief.x + ne*4*ws + 0);
                    auto cb12 = read4vec<w2>(cur_belief.x + ne*4*ws + 4*w1);
                    auto cb21 = read4vec<w1>(cur_belief.x + ne*4*ws + 4*ws);
                    auto cb22 = read4vec<w2>(cur_belief.x + ne*4*ws + 4*(ws+w1));

                    // let's approximately l1 normalize everything edges to avoid any numerical problems later
                    Float4 scales_for_unit_l1 = approx_rcp(horizontal_add(
                                horizontal_add(sum(cb11), sum(cb12)),
                                horizontal_add(sum(cb21), sum(cb22))));

                    store4vec<w1>(cur_belief.x + ne*4*ws + 0,         cb11*scales_for_unit_l1.broadcast<0>());
                    store4vec<w2>(cur_belief.x + ne*4*ws + 4*w1,      cb12*scales_for_unit_l1.broadcast<1>());
                    store4vec<w1>(cur_belief.x + ne*4*ws + 4*ws,      cb21*scales_for_unit_l1.broadcast<2>());
                    store4vec<w2>(cur_belief.x + ne*4*ws + 4*(ws+w1), cb22*scales_for_unit_l1.broadcast<3>());
                }
            }
};


//! The solver's device implementation is one template over the bead kernel (`DeviceRotamer` in
//! `device_rotamer.cu`), instantiated there once per kernel, so a bead type has a device node only where
//! that file instantiates it.  A bead type without one gives no device node, which `deriv_engine.h`
//! reads as "this node has no device implementation".
template <typename BT>
struct RotamerDeviceNode {
    constexpr static bool exists = false;
    static DeviceNode* make(DeviceGraph&, AccumView, const DeviceInteractionData&,
            const vector<DeviceCoord*>&, const vector<int>&, const vector<int>&, const vector<int>&,
            const vector<int>&, float, int, float, int) {
        return nullptr;
    }
};

template <>
struct RotamerDeviceNode<PosQuadSplineInteraction> {
    constexpr static bool exists = true;
    static DeviceNode* make(DeviceGraph& g, AccumView potential, const DeviceInteractionData& ig,
            const vector<DeviceCoord*>& onebody, const vector<int>& bead_n_rot,
            const vector<int>& bead_residue, const vector<int>& bead_rot, const vector<int>& n_residue,
            float damping, int max_iter, float tol, int iteration_chunk_size) {
        return device_rotamer(g, potential, ig, onebody, bead_n_rot, bead_residue, bead_rot, n_residue,
                damping, max_iter, tol, iteration_chunk_size);
    }
};

template <>
struct RotamerDeviceNode<CGShortPairInteraction> {
    constexpr static bool exists = true;
    static DeviceNode* make(DeviceGraph& g, AccumView potential, const DeviceInteractionData& ig,
            const vector<DeviceCoord*>& onebody, const vector<int>& bead_n_rot,
            const vector<int>& bead_residue, const vector<int>& bead_rot, const vector<int>& n_residue,
            float damping, int max_iter, float tol, int iteration_chunk_size) {
        return device_cg_pair_short(g, potential, ig, onebody, bead_n_rot, bead_residue, bead_rot, n_residue,
                damping, max_iter, tol, iteration_chunk_size);
    }
};


template <typename BT>
array<int,UPPER_ROT> calculate_n_elem(InteractionGraph<BT> &igraph) {
    array<int,UPPER_ROT> result; // 0-rot is included
    for(int& i: result) i=0;

    unordered_map<unsigned,set<unsigned>> unique_ids;
    for(int ne: range(igraph.n_elem1)) {
        unsigned id = igraph.id1[ne];
        unsigned selector = (1u<<n_bit_rotamer) - 1u;
        unsigned   rot = id & selector; id >>= n_bit_rotamer;
        unsigned n_rot = id & selector; id >>= n_bit_rotamer;
        if(rot>=n_rot) throw string("invalid rotamer number");
        unique_ids[n_rot].insert(id);
    }
    for(auto& kv: unique_ids) {
        if(kv.first!=1 && kv.first!=3 && kv.first!=6)  // the only node holders that exist
            throw string("invalid rotamer count ")+to_string(kv.first);
        result.at(kv.first) = kv.second.size();
    }
    return result;
}


template <typename BT>
struct RotamerSidechain: public PotentialNode {
    vector<CoordNode*> prob_nodes;
    int n_prob_nodes;
    InteractionGraph<BT> igraph;
    array<int,UPPER_ROT> n_elem_rot;
    int n_elem_sum;
    int max_n_edge;

    typedef NodeHolder<BT::log_domain> Nodes;
    typedef EdgeHolder<BT::log_domain> Edges;

    Nodes* node_holders_matrix[UPPER_ROT];
    Nodes  nodes1, nodes3, nodes6; // FIXME initialize these with sane max_n_edge

    Edges* edge_holders_matrix[UPPER_ROT][UPPER_ROT];
    Edges edges11, edges13, edges16, edges33, edges36, edges66; // FIXME initialize these with sane max_n_edge


    float damping;
    int   max_iter;
    float tol;
    int   iteration_chunk_size;


    long n_bad_solve;

    RotamerSidechain(hid_t grp, CoordNode &pos_node_, vector<CoordNode*> prob_nodes_):
        PotentialNode(),
        prob_nodes(prob_nodes_),
        n_prob_nodes(prob_nodes.size()),
        igraph(open_group(grp,"pair_interaction").get(), &pos_node_),
        n_elem_rot(calculate_n_elem(igraph)),
	n_elem_sum( n_elem_rot[1] + n_elem_rot[3] + n_elem_rot[6]),
        max_n_edge(h5::read_attribute<int>(grp, "pair_interaction", "max_n_edge", n_elem_sum*n_elem_sum)),

        nodes1(1,n_elem_rot[1]),
        nodes3(3,n_elem_rot[3]),
        nodes6(6,n_elem_rot[6]),

        edges11(nodes1,nodes1, min(n_elem_rot[1]*(n_elem_rot[1]+1)/2 , max_n_edge) ),
        edges13(nodes1,nodes3, min(n_elem_rot[1]* n_elem_rot[3]      , max_n_edge) ),
        edges16(nodes1,nodes6, min(n_elem_rot[1]* n_elem_rot[6]      , max_n_edge) ),
        edges33(nodes3,nodes3, min(n_elem_rot[3]*(n_elem_rot[3]+1)/2 , max_n_edge) ),
        edges36(nodes3,nodes6, min(n_elem_rot[3]* n_elem_rot[6]      , max_n_edge) ),
        edges66(nodes6,nodes6, min(n_elem_rot[6]*(n_elem_rot[6]+1)/2 , max_n_edge) ),

        damping (read_attribute<float>(grp, ".", "damping")),
        max_iter(read_attribute<int  >(grp, ".", "max_iter")),
        tol     (read_attribute<float>(grp, ".", "tol")),
        iteration_chunk_size(read_attribute<int>(grp, ".", "iteration_chunk_size")),

        n_bad_solve(0)
    {
        if(!(0.f <= damping && damping < 1.f)) throw string("rotamer damping must be in [0,1)");
        if(iteration_chunk_size < 1) throw string("rotamer iteration_chunk_size must be at least 1");

        for(int i: range(UPPER_ROT)) node_holders_matrix[i] = nullptr;
        node_holders_matrix[1] = &nodes1;
        node_holders_matrix[3] = &nodes3;
        node_holders_matrix[6] = &nodes6;

        for(int i: range(UPPER_ROT)) for(int j: range(UPPER_ROT)) edge_holders_matrix[i][j] = nullptr;
        edge_holders_matrix[1][1] = &edges11;
        edge_holders_matrix[1][3] = &edges13;
        edge_holders_matrix[1][6] = &edges16;
        edge_holders_matrix[3][3] = &edges33;
        edge_holders_matrix[3][6] = &edges36;
        edge_holders_matrix[6][6] = &edges66;

        for(int i: range(prob_nodes.size())) 
            if(igraph.pos_node1->n_elem != prob_nodes[i]->n_elem)
                throw string("rotamer positions have " + to_string(igraph.pos_node1->n_elem) +
                        " elements but the " + to_string(i) + "-th (0-indexed) probability node has only " +
                        to_string(prob_nodes[i]->n_elem) + " elements.");

        if(logging(LOG_DETAILED))
            default_logger->add_logger<long>("rotamer_bad_solves_cumulative", {1},
                    [&](long* buffer) {buffer[0]=n_bad_solve;});

        if(logging(LOG_DETAILED)) {
            default_logger->add_logger<float>("rotamer_free_energy", {nodes1.n_elem+nodes3.n_elem+nodes6.n_elem}, 
                    [&](float* buffer) {
                       auto en = residue_free_energies();
                       copy(begin(en), end(en), buffer);});

            default_logger->add_logger<float>("rotamer_potential", {nodes1.n_elem+nodes3.n_elem+nodes6.n_elem}, 
                    [&](float* buffer) {
                       auto en = residue_entropy<0>();
                       copy(begin(en), end(en), buffer);});

            default_logger->add_logger<float>("rotamer_entropy", {nodes1.n_elem+nodes3.n_elem+nodes6.n_elem}, 
                    [&](float* buffer) {
                       auto en = residue_entropy<1>();
                       copy(begin(en), end(en), buffer);});

            for(int npn: range(n_prob_nodes))
                default_logger->add_logger<float>(("rotamer_1body_energy" + to_string(npn)).c_str(),
                        {nodes1.n_elem+nodes3.n_elem+nodes6.n_elem}, [npn,this](float* buffer) {
                            auto en = this->rotamer_1body_energy(npn);
                            copy(begin(en), end(en), buffer);});
        }
    }

    virtual vector<float> get_value_by_name(const char* log_name) override {
        int n_node = nodes1.n_elem + nodes3.n_elem + nodes6.n_elem;

        if(!strcmp(log_name, "rotamer_free_energy")) {
            return residue_free_energies();
        } else if(!strcmp(log_name, "rotamer_1body_energy")) {
            int n_elem = 0; for(auto& i: n_elem_rot) n_elem += i;
            vector<float> result(n_elem*n_prob_nodes);

            for(int npn: range(n_prob_nodes)) {
                auto energies = rotamer_1body_energy(npn);
                if(energies.size() != size_t(n_elem)) throw string("impossible");
                for(int i: range(n_elem))
                    result[i*n_prob_nodes + npn] = energies[i];
            }

            return result;
        } else if(!strcmp(log_name, "count_edges_by_type")) {
            return igraph.count_edges_by_type();
        } else if(!strcmp(log_name, "n_node")) {
            vector<float> ret(1, float(n_node));
            return ret;
        } else if(!strcmp(log_name, "node_energy")) {
            vector<float> node_energy(n_node*6);

            int nn = 0; // global node counter
            vector<int> node_starts(7,0);
            for(const Nodes& nodes: {cref(nodes1), cref(nodes3), cref(nodes6)}) {
                int n_rot = nodes.n_rot;
                node_starts[n_rot] = nn;
                // the solver stores the rotamer's probability, or in the log representation its logarithm
                for(int ne=0; ne<nodes.n_elem; ++ne, ++nn)  // increment both global and local counters
                    for(int nr=0; nr<6; ++nr)
                        node_energy[nn*6+nr] = (nr<n_rot)
                            ? nodes.energy_offset[ne] - (BT::log_domain ? nodes.prob(nr,ne)
                                                                         : logf(nodes.prob(nr,ne)))
                            : 1e5f;
            }
            return node_energy;
        } else if(!strcmp(log_name, "edge_energy") || !strcmp(log_name, "edge_marginal_in_graph_order")) {
            vector<float> edge_value(n_node*n_node*6*6, 0.f);

            vector<int> node_starts(7,0);
            node_starts[1] = 0;
            node_starts[3] = nodes1.n_elem;
            node_starts[6] = nodes1.n_elem+nodes3.n_elem;

            bool do_marginal = !strcmp(log_name, "edge_marginal_in_graph_order");

            if(do_marginal) {
                // We pre-fill with the uncorrelated marginals because this is the assumption 
                // for all zero-edges in belief propagation
                
                vector<float> node_marginal(n_node*6,0.f);
                int nn=0;
                for(const Nodes& nodes: {cref(nodes1), cref(nodes3), cref(nodes6)}) {
                    int n_rot = nodes.n_rot;
                    for(int ne=0; ne<nodes.n_elem; ++ne, ++nn)  // increment both global and local counters
                        for(int nr=0; nr<6; ++nr)
                            node_marginal[nn*6+nr] = (nr<n_rot) ? nodes.marginal_at(nr,ne) : 0.f;
                }

                for(int i1=0; i1<n_node; ++i1)
                    for(int i2=0; i2<n_node; ++i2)
                        for(int nr1=0; nr1<6; ++nr1)
                            for(int nr2=0; nr2<6; ++nr2)
                                edge_value[((i1*n_node + i2)*6 + nr1)*6 + nr2] =
                                    (i1==i2)
                                        ? node_marginal[i1*6+nr1] * (nr1==nr2)
                                        : node_marginal[i1*6+nr1] * node_marginal[i2*6+nr2];
            }

            for(const Edges& edges: {cref(edges11), cref(edges33), cref(edges36), cref(edges66)}) {
                int n_rot1 = edges.n_rot1;
                int n_rot2 = edges.n_rot2;

                for(int ne=0; ne<edges.nodes_to_edge.n_edge; ++ne) {
                    int i1 = node_starts[n_rot1] + edges.edge_indices1[ne];
                    int i2 = node_starts[n_rot2] + edges.edge_indices2[ne];

                    for(int nr1=0; nr1<n_rot1; ++nr1)
                        for(int nr2=0; nr2<n_rot2; ++nr2)
                            edge_value[((i1*n_node + i2)*6 + nr1)*6 + nr2] =
                                edge_value[((i2*n_node + i1)*6 + nr2)*6 + nr1] =
                                    do_marginal
                                        ? edges.marginal(nr1*n_rot2 + nr2, ne)
                                        : edges.energy_offset[ne]
                                            - (BT::log_domain ? edges.prob(nr1*ru(n_rot2) + nr2, ne)
                                                              : logf(edges.prob(nr1*ru(n_rot2) + nr2, ne)));
                }
            }

            return edge_value;
        } else if(!strcmp(log_name, "read n_bad_solve")) {
            return vector<float>(1, float(n_bad_solve));
        } else if(!strcmp(log_name, "read n_bad_solve and reset")) {
            vector<float> ret(1, float(n_bad_solve));
            n_bad_solve = 0;
            return ret;
        } else {
            throw string("Value ") + log_name + string(" not implemented");
        }
    }

    virtual void compute_value(ComputeMode mode) override {
        fill_holders();
        auto solve_results = solve_for_marginals();
        if(!(solve_results.second <= tol))  // not converged, or NaN
            n_bad_solve++;

        propagate_derivatives();
        if(mode==PotentialAndDerivMode) potential = calculate_energy_from_marginals();
    }

    void fill_holders()
    {
        for(int n_rot1: range(UPPER_ROT))
            for(int n_rot2: range(UPPER_ROT))
                if(edge_holders_matrix[n_rot1][n_rot2])
                    edge_holders_matrix[n_rot1][n_rot2]->reset();

        for(int n_rot: range(UPPER_ROT))
            if(node_holders_matrix[n_rot])
                node_holders_matrix[n_rot]->reset();

        vector<VecArray> energy_1body;
        energy_1body.reserve(n_prob_nodes);
        for(int i: range(n_prob_nodes)) 
            energy_1body.emplace_back(prob_nodes[i]->output);

        for(int n: range(igraph.n_elem1)) {
            unsigned id = igraph.id1[n];
            unsigned selector = (1u<<n_bit_rotamer) - 1u;
            unsigned rot      = id & selector; id >>= n_bit_rotamer;
            unsigned n_rot    = id & selector; id >>= n_bit_rotamer;
            int index = igraph.loc1[n];

            float energy = 0.f;
            for(auto &a: energy_1body) energy += a(0,index);

            // at this point, the node "prob" is really energy
            node_holders_matrix[n_rot]->prob(rot,id) += energy;
        }

        // Fill edge energies
        igraph.compute_edges();

        const unsigned selector = (1u<<n_bit_rotamer) - 1u;
        for(int ne=0; ne<igraph.n_edge; ++ne) {
            int   id1  = igraph.id1[igraph.edge_indices1[ne]];
            int   id2  = igraph.id2[igraph.edge_indices2[ne]];

            if((id1&(selector<<n_bit_rotamer)) > (id2&(selector<<n_bit_rotamer))) swap(id1,id2);

            unsigned   rot1 = id1 & selector; id1 >>= n_bit_rotamer;
            unsigned   rot2 = id2 & selector; id2 >>= n_bit_rotamer;

            unsigned n_rot1 = id1 & selector; id1 >>= n_bit_rotamer;
            unsigned n_rot2 = id2 & selector; id2 >>= n_bit_rotamer;

            edge_holders_matrix[n_rot1][n_rot2]->add_to_edge(ne, igraph.edge_value[ne], id1, rot1, id2, rot2);
        }

        // for edges with a 1, we can just move it
        for(int n_rot: range(2,UPPER_ROT))
            if(edge_holders_matrix[1][n_rot])
                edge_holders_matrix[1][n_rot]->move_edge_energy_to_node2();

        for(int n_rot: range(1,UPPER_ROT))
            if(node_holders_matrix[n_rot])
                node_holders_matrix[n_rot]->convert_energy_to_prob();
        // the moved 1xN edges keep their energies, which the per-residue logs split
        for(int n_rot1: range(UPPER_ROT))
            for(int n_rot2: range(UPPER_ROT))
                if(edge_holders_matrix[n_rot1][n_rot2] && !(n_rot1==1 && n_rot2>1))
                    edge_holders_matrix[n_rot1][n_rot2]->convert_energy_to_prob();
    }

    float calculate_energy_from_marginals() {
        // marginals must already have been solved
        // since edges1x were folded into the node energies, they should not be accumulated here
        float en = 0.f;
        for(int nn: range(nodes1 .n_elem)) en += nodes1 .template node_free_energy<1>  (nn);
        for(int nn: range(nodes3 .n_elem)) en += nodes3 .template node_free_energy<3>  (nn);
        for(int nn: range(nodes6 .n_elem)) en += nodes6 .template node_free_energy<6>  (nn);
        for(int ne: range(edges11.nodes_to_edge.n_edge)) en += edges11.energy_offset[ne];
        for(int ne: range(edges33.nodes_to_edge.n_edge)) en += edges33.template edge_free_energy<3,3>(ne);
        for(int ne: range(edges36.nodes_to_edge.n_edge)) en += edges36.template edge_free_energy<3,6>(ne);
        for(int ne: range(edges66.nodes_to_edge.n_edge)) en += edges66.template edge_free_energy<6,6>(ne);
        return en;
    }

    // a 1xN edge was moved into its second node's energy, so half of its expected pair energy goes back to its
    // first node, as every other edge is split between its two residues
    template <int N_ROT2>
    void split_moved_edge(vector<float>& e1, vector<float>& e2, Edges& edges, Nodes& nodes2) {
        for(int ne: range(edges.nodes_to_edge.n_edge)) {
            int nr = edges.edge_indices2[ne];
            float en = 0.f;
            for(int no: range(N_ROT2)) en += nodes2.marginal_at(no,nr) * edges.prob(no,ne);
            e1[edges.edge_indices1[ne]] += 0.5*en;
            e2[nr]                      -= 0.5*en;
        }
    }

    vector<float> residue_free_energies() {
        vector<float> e1(nodes1.n_elem, 0.f);
        vector<float> e3(nodes3.n_elem, 0.f);
        vector<float> e6(nodes6.n_elem, 0.f);

        for(int nn: range(nodes1 .n_elem)) {float en = nodes1.template node_free_energy<1>(nn); e1[nn] += en;}
        for(int nn: range(nodes3 .n_elem)) {float en = nodes3.template node_free_energy<3>(nn); e3[nn] += en;}
        for(int nn: range(nodes6 .n_elem)) {float en = nodes6.template node_free_energy<6>(nn); e6[nn] += en;}

        for(int ne: range(edges11.nodes_to_edge.n_edge)) {
            float en = edges11.energy_offset[ne];
            e1[edges11.edge_indices1[ne]] += 0.5*en;
            e1[edges11.edge_indices2[ne]] += 0.5*en;
        }
        split_moved_edge<3>(e1, e3, edges13, nodes3);
        split_moved_edge<6>(e1, e6, edges16, nodes6);

        for(int ne: range(edges33.nodes_to_edge.n_edge)) {
            float en = edges33.template edge_free_energy<3,3>(ne);
            e3[edges33.edge_indices1[ne]] += 0.5*en;
            e3[edges33.edge_indices2[ne]] += 0.5*en;
        }

        for(int ne: range(edges36.nodes_to_edge.n_edge)) {
            float en = edges36.template edge_free_energy<3,6>(ne);
            e3[edges36.edge_indices1[ne]] += 0.5*en;
            e6[edges36.edge_indices2[ne]] += 0.5*en;
        }

        for(int ne: range(edges66.nodes_to_edge.n_edge)) {
            float en = edges66.template edge_free_energy<6,6>(ne);
            e6[edges66.edge_indices1[ne]] += 0.5*en;
            e6[edges66.edge_indices2[ne]] += 0.5*en;
        }

        return arrange_energies(e1,e3,e6);
    }

    // add to split the potential and entropy
    template<int EType>
    vector<float> residue_entropy() {
        vector<float> e1(nodes1.n_elem, 0.f);
        vector<float> e3(nodes3.n_elem, 0.f);
        vector<float> e6(nodes6.n_elem, 0.f);

        for(int nn: range(nodes1 .n_elem)) {float en = nodes1.template node_entropy<1,EType>(nn); e1[nn] += en;}
        for(int nn: range(nodes3 .n_elem)) {float en = nodes3.template node_entropy<3,EType>(nn); e3[nn] += en;}
        for(int nn: range(nodes6 .n_elem)) {float en = nodes6.template node_entropy<6,EType>(nn); e6[nn] += en;}

        if (EType == 0) {
            for(int ne: range(edges11.nodes_to_edge.n_edge)) {
                float en = edges11.energy_offset[ne];
                e1[edges11.edge_indices1[ne]] += 0.5*en;
                e1[edges11.edge_indices2[ne]] += 0.5*en;
            }
            split_moved_edge<3>(e1, e3, edges13, nodes3);
            split_moved_edge<6>(e1, e6, edges16, nodes6);
        }

        for(int ne: range(edges33.nodes_to_edge.n_edge)) {
            float en = edges33.template edge_entropy<3,3,EType>(ne);
            e3[edges33.edge_indices1[ne]] += 0.5*en;
            e3[edges33.edge_indices2[ne]] += 0.5*en;
        }

        for(int ne: range(edges36.nodes_to_edge.n_edge)) {
            float en = edges36.template edge_entropy<3,6,EType>(ne);
            e3[edges36.edge_indices1[ne]] += 0.5*en;
            e6[edges36.edge_indices2[ne]] += 0.5*en;
        }

        for(int ne: range(edges66.nodes_to_edge.n_edge)) {
            float en = edges66.template edge_entropy<6,6,EType>(ne);
            e6[edges66.edge_indices1[ne]] += 0.5*en;
            e6[edges66.edge_indices2[ne]] += 0.5*en;
        }

        return arrange_energies(e1,e3,e6);
    }

    vector<float> rotamer_1body_energy(int prob_node_index) {
        vector<float> e1(nodes1.n_elem, 0.f);
        vector<float> e3(nodes3.n_elem, 0.f);
        vector<float> e6(nodes6.n_elem, 0.f);

        VecArray energy_1body = prob_nodes[prob_node_index]->output;
        for(int n: range(igraph.n_elem1)) {
            unsigned id = igraph.id1[n];
            unsigned selector = (1u<<n_bit_rotamer) - 1u;
            unsigned rot      = id & selector; id >>= n_bit_rotamer;
            unsigned n_rot    = id & selector; id >>= n_bit_rotamer;
            int index = igraph.loc1[n];

            switch(n_rot) {
                case 1: e1[id] += nodes1.marginal_at(rot,id) * energy_1body(0,index); break;
                case 3: e3[id] += nodes3.marginal_at(rot,id) * energy_1body(0,index); break;
                case 6: e6[id] += nodes6.marginal_at(rot,id) * energy_1body(0,index); break;
                default: throw string("impossible");
            }
        }

        return arrange_energies(e1,e3,e6);
    }

    vector<float> arrange_energies(const vector<float>& e1, const vector<float>& e3, const vector<float>& e6) {
        vector<float> energies(n_elem_rot[1]+n_elem_rot[3]+n_elem_rot[6]);
        auto en_loc = begin(energies);

        set<unsigned> known_ids;

        for(int ne: range(igraph.n_elem1)) {
            unsigned id = igraph.id1[ne];
            unsigned selector = (1u<<n_bit_rotamer) - 1u;
            if(id&selector) continue; // only count on the 0th rotamer
            if(known_ids.find(id)!=known_ids.end()) continue; //may be multiple beads
            known_ids.insert(id);
            id>>=n_bit_rotamer;
            unsigned n_rot = id & selector;
            id>>=n_bit_rotamer;  // now id contains the local alignment

            switch(n_rot) {
                case 1: *en_loc = e1[id]; ++en_loc; break;
                case 3: *en_loc = e3[id]; ++en_loc; break;
                case 6: *en_loc = e6[id]; ++en_loc; break;
                default: throw string("impossible");
            }
        }

        if(en_loc != end(energies)) throw string("wrong number of residues");
        return energies;
    }

    void propagate_derivatives() {
        for(auto &el: edges11.edge_loc)
            igraph.edge_sensitivity[el.edge_num] = 1.f;
        for(auto &el: edges13.edge_loc)
            igraph.edge_sensitivity[el.edge_num] = nodes3 .marginal_at(el.dim, edges13.edge_indices2[el.ne]);
        for(auto &el: edges16.edge_loc)
            igraph.edge_sensitivity[el.edge_num] = nodes6 .marginal_at(el.dim, edges16.edge_indices2[el.ne]);
        for(auto edge_set: {&edges33,&edges36,&edges66})
            for(auto &el: edge_set->edge_loc)
                igraph.edge_sensitivity[el.edge_num] = edge_set->marginal(el.dim, el.ne);
        igraph.propagate_derivatives();

        vector<VecArray> sens_1body;
        sens_1body.reserve(n_prob_nodes);
        for(int i: range(n_prob_nodes)) 
            sens_1body.emplace_back(prob_nodes[i]->sens);

        for(int n: range(igraph.n_elem1)) {
            unsigned id = igraph.id1[n];
            unsigned selector = (1u<<n_bit_rotamer) - 1u;
            unsigned rot      = id & selector; id >>= n_bit_rotamer;
            unsigned n_rot    = id & selector; id >>= n_bit_rotamer;

            for(int i: range(n_prob_nodes)) {
                Nodes* nh = node_holders_matrix[n_rot];
                sens_1body[i](0,igraph.loc1[n]) += nh->marginal_at(rot,id);
            }
        }
    }


    void calculate_new_beliefs(float damping_for_this_iteration, bool do_swap_for_initial=false) {
        copy(nodes3.prob, nodes3.cur_belief);
        copy(nodes6.prob, nodes6.cur_belief);
        edges33.template update_beliefs<3,3>();
        edges36.template update_beliefs<3,6>();
        edges66.template update_beliefs<6,6>();

        if(do_swap_for_initial) {
            // we want the "old" values here
            nodes3.swap_beliefs();
            nodes6.swap_beliefs();
        }
        nodes3.template standardize_belief_update<3>(damping_for_this_iteration);
        nodes6.template standardize_belief_update<6>(damping_for_this_iteration);
    }
    

    pair<int,float> solve_for_marginals() {
        // first initialize old node beliefs to just be probability
        // this may affect the final answer since belief propagation is minimizing a non-convex function
        for(auto nh: node_holders_matrix)
            if(nh)
                for(int no: range(nh->n_rot))
                    for(int ne: range(nh->n_elem))
                        nh->old_belief(no,ne) = nh->prob(no,ne);

        edges33.template initialize_messages<3,3>();
        edges36.template initialize_messages<3,6>();
        edges66.template initialize_messages<6,6>();

        calculate_new_beliefs(0.f, true);
        float max_deviation = 1e10f;
        int iter = 0;

        for(; max_deviation>tol && iter<max_iter; iter+=iteration_chunk_size) {
            for(int j=0; j<iteration_chunk_size; ++j) {
                nodes3 .swap_beliefs();
                nodes6 .swap_beliefs();
                edges33.swap_beliefs();
                edges36.swap_beliefs();
                edges66.swap_beliefs();
                calculate_new_beliefs(damping);
            }

            // the damped update moves each belief by (1-damping) times the residual of the undamped update
            max_deviation = max_keep_nan(nodes3.max_deviation(), nodes6.max_deviation()) / (1.f-damping);
        }

        nodes1 .template calculate_marginals<1>  ();
        nodes3 .template calculate_marginals<3>  ();
        nodes6 .template calculate_marginals<6>  ();
        edges11.template calculate_marginals<1,1>();
        edges33.template calculate_marginals<3,3>();
        edges36.template calculate_marginals<3,6>();
        edges66.template calculate_marginals<6,6>();
        return make_pair(iter, max_deviation);
    }

    virtual std::vector<float> get_param() const override {return igraph.get_param();}
#ifdef PARAM_DERIV
    virtual std::vector<float> get_param_deriv() override {return igraph.get_param_deriv();}
#endif
    virtual void set_param(const std::vector<float>& new_param) override {igraph.set_param(new_param);}

    virtual DeviceNode* make_device(DeviceGraph& g, const vector<DerivComputation*>& systems) override {
        if(!RotamerDeviceNode<BT>::exists) return nullptr;
        vector<const InteractionGraph<BT>*> igs;
        vector<int> bead_n_rot, bead_residue, bead_rot, n_residue;
        vector<DeviceCoord*> onebody;
        for(auto pn: prob_nodes) onebody.push_back(&g.coord(*pn));
        const unsigned selector = (1u<<n_bit_rotamer) - 1u;
        for(auto s: systems) {
            auto& n = static_cast<RotamerSidechain&>(*s);
            if(n.damping != damping || n.max_iter != max_iter || n.tol != tol ||
                    n.iteration_chunk_size != iteration_chunk_size)
                throw string("the device engine shares rotamer's solver settings between systems");
            igs.push_back(&n.igraph);
            for(int nr: {1, 3, 6}) n_residue.push_back(n.n_elem_rot[nr]);
            for(int i: range(n.igraph.n_elem1)) {
                unsigned id = n.igraph.id1[i];
                bead_rot.push_back(id & selector); id >>= n_bit_rotamer;
                bead_n_rot.push_back(id & selector); id >>= n_bit_rotamer;
                bead_residue.push_back(id);
            }
        }
        return RotamerDeviceNode<BT>::make(g, g.potential_of(*this), device_interaction_data(g, igs),
                onebody, bead_n_rot, bead_residue, bead_rot, n_residue,
                damping, max_iter, tol, iteration_chunk_size);
    }
};

template <typename BT>
struct RegisterRotamerSidechain {
    RegisterRotamerSidechain(string name_prefix) {
        NodeCreationFunction f = [name_prefix](hid_t grp, const ArgList& args) {
            if(args.size()<1u) throw string("node " + name_prefix + " needs at least 1 arg");
            ArgList args_rest;
            for(int i: range(1,args.size())) args_rest.push_back(args[i]);
            return new RotamerSidechain<BT>(grp, *args[0], args_rest);};
        add_node_creation_function(name_prefix, f);
    }
};

static RegisterRotamerSidechain<preferred_bead_type> rotamer_node ("rotamer");

// The CG-DM short-range side-chain pair table (`parameters/cg_dm/sidechain_pair.h5`), on the same belief
// propagation over rotamer states: one solver, with the F0b and the F4b pairs mixed in its edges.
static RegisterRotamerSidechain<CGShortPairInteraction> cg_pair_short_node ("cg_pair_short");
