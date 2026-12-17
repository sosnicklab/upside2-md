#include "deriv_engine.h"
#include "h5_support.h"
#include "vector_math.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace h5;
using namespace std;

// The angle of (x, y), within 1e-5 of atan2: used only to find the directions an occluder can reach, and the
// window it opens is widened by one direction on each side.
static inline float window_angle(float y, float x) {
    float ax = fabsf(x), ay = fabsf(y);
    float a  = min(ax, ay) / max(ax, ay);
    float s  = a*a;
    float r  = ((-0.0464964749f*s + 0.15931422f)*s - 0.327622764f)*s*a + a;
    if(ay > ax) r = 0.5f*M_PI_F - r;
    if(x < 0.f) r = M_PI_F - r;
    return y < 0.f ? -r : r;
}

// The lipid-facing score of each residue for the channel membrane potential: the fraction of n_rotation orientations
// about the membrane normal in which the residue's CB is outermost along at least one of the four in-plane axes.
// Outermost along the direction u is the CB's exposure exp(-occlusion_strength * O(u)), where O(u) sums over the other
// CBs ahead(a) * tube(p) * layer(dz): a the distance of that CB ahead along u, p its lateral offset from the line,
// dz the height difference, each a compact sigmoid.  Direction k is k*dtheta with dtheta = (pi/2)/n_rotation, so the
// four axes of rotation r are the directions r, r+n_rotation, r+2 n_rotation and r+3 n_rotation, and the score is
//     S = (1/n_rotation) sum_r [1 - prod_q (1 - e_{r + q n_rotation})].
// Every term is smooth in the coordinates, so the score has a derivative everywhere and at every depth.
struct Surface : public CoordNode
{
    CoordNode& cb_pos;

    int   n_rotation;
    int   n_dir;
    float dtheta;
    float tube_radius;
    float tube_sharpness;
    float layer_half_height;
    float layer_sharpness;
    float ahead_sharpness;
    float occlusion_strength;
    float tube_reach;      // largest lateral offset with a nonzero tube weight
    float layer_reach;     // largest height difference with a nonzero layer weight

    vector<int>   index;   // the CB rows that take part, as candidates and as occluders
    vector<float> ux;      // directions, stored twice over so that every window of directions is contiguous
    vector<float> uy;
    vector<int>   order;   // positions in index, sorted by height
    vector<float> occlusion;   // 2 n_dir per entry of index, the second half folded onto the first
    vector<float> exposure;    // n_dir per entry of index
    vector<float> d_occlusion; // dE/dO, 2 n_dir per entry of index, the second half a copy of the first

    struct Pair {
        int   i, j;        // candidate and occluder, positions in index
        float dx, dy, dz;  // r_j - r_i
        float kz, d_kz;    // layer weight and its derivative in |dz|
        int   k0, nk;      // the window of directions, indices into the doubled direction arrays, nk a multiple of 4
    };
    vector<Pair> pairs;

    Surface(hid_t grp, CoordNode& cb_pos_):
        CoordNode(cb_pos_.n_elem, 1),
        cb_pos(cb_pos_),
        n_rotation        (read_attribute<int>  (grp, ".", "n_rotation")),
        n_dir             (4*n_rotation),
        dtheta            (0.5f*M_PI_F/n_rotation),
        tube_radius       (read_attribute<float>(grp, ".", "tube_radius")),
        tube_sharpness    (read_attribute<float>(grp, ".", "tube_sharpness")),
        layer_half_height (read_attribute<float>(grp, ".", "layer_half_height")),
        layer_sharpness   (read_attribute<float>(grp, ".", "layer_sharpness")),
        ahead_sharpness   (read_attribute<float>(grp, ".", "ahead_sharpness")),
        occlusion_strength(read_attribute<float>(grp, ".", "occlusion_strength")),
        tube_reach        (tube_radius + 1.f/tube_sharpness),
        layer_reach       (layer_half_height + 1.f/layer_sharpness),
        index             (get_dset_size(1, grp, "index")[0]),
        ux(2*n_dir), uy(2*n_dir),
        order(index.size()),
        occlusion  (index.size()*2*n_dir),
        exposure   (index.size()*n_dir),
        d_occlusion(index.size()*2*n_dir)
    {
        check_elem_width_lower_bound(cb_pos, 3);
        if(n_rotation < 1) throw string("surface n_rotation must be at least 1");
        if(tube_radius*tube_sharpness <= 1.f || layer_half_height*layer_sharpness <= 1.f)
            throw string("surface tube_radius and layer_half_height must exceed the widths of their sigmoids");
        if(tube_reach*ahead_sharpness <= 1.f)
            throw string("surface tube reach must exceed the ahead sigmoid's width, so that an occluder behind the CB "
                         "outside the tube's reach has no weight");
        traverse_dset<1, int>(grp, "index", [&](size_t ne, int x) {
                if(x<0 || x>=cb_pos.n_elem) throw string("surface index outside its CB input");
                index[ne] = x;});
        for(int k: range(2*n_dir)) {
            ux[k] = cosf(k*dtheta);
            uy[k] = sinf(k*dtheta);
        }
        for(int ne: range(int(index.size()))) order[ne] = ne;
    }

    // Every candidate i and occluder j != i within the layer, with a window of directions that holds every
    // direction in which j has weight.  A window is centred on the angle of j: within asin(tube_reach/dist) of it
    // when j is beyond the tube's reach (outside, j is outside the tube), otherwise within
    // pi/2 + asin(ahead_reach/dist) of it (outside, j is behind the CB by more than the ahead sigmoid's width), and
    // widened by one direction on each side and to a multiple of 4; the directions it adds have no weight.
    void find_pairs(VecArray pos) {
        float ahead_reach = 1.f/ahead_sharpness;
        pairs.clear();
        for(int a: range(int(order.size()))) {
            int i = order[a];
            float xi = pos(0, index[i]), yi = pos(1, index[i]), zi = pos(2, index[i]);
            for(int dir: {-1, 1}) {
                for(int b = a+dir; b >= 0 && b < int(order.size()); b += dir) {
                    int j = order[b];
                    float dz = pos(2, index[j]) - zi;
                    if(fabsf(dz) >= layer_reach) break;
                    auto kz = compact_sigmoid(fabsf(dz) - layer_half_height, layer_sharpness);
                    if(kz.x() == 0.f) continue;
                    float dx = pos(0, index[j]) - xi;
                    float dy = pos(1, index[j]) - yi;
                    float dist = sqrtf(dx*dx + dy*dy);

                    float half_width = 0.5f*M_PI_F;   // half the angle of the window, before its widening
                    if(dist > tube_reach) {
                        float x = tube_reach/dist;
                        half_width = window_angle(x, sqrtf(1.f - x*x));                  // asin(x)
                    } else if(dist > ahead_reach) {
                        float x = ahead_reach/dist;
                        half_width = 0.5f*M_PI_F + window_angle(x, sqrtf(1.f - x*x));
                    } else {
                        half_width = M_PI_F;
                    }
                    int k0 = 0, nk = n_dir;
                    if(half_width < M_PI_F) {
                        float phi = window_angle(dy, dx);
                        int k_first = int(floorf((phi - half_width)/dtheta)) - 1;
                        nk = (int(ceilf((phi + half_width)/dtheta)) + 2 - k_first + 3) & ~3;
                        if(nk >= n_dir) nk = n_dir;
                        else            k0 = (k_first % n_dir + n_dir) % n_dir;
                    }
                    pairs.push_back(Pair{i, j, dx, dy, dz, kz.x(), kz.y(), k0, nk});
                }
            }
        }
    }

    virtual void compute_value(ComputeMode mode) override {
        VecArray pos = cb_pos.output;
        sort(order.begin(), order.end(), [&](int i, int j) {return pos(2, index[i]) < pos(2, index[j]);});

        find_pairs(pos);

        Float4 ahead_s(ahead_sharpness), tube_r(tube_radius), tube_s(tube_sharpness);
        fill(occlusion.begin(), occlusion.end(), 0.f);
        for(const Pair& p: pairs) {
            float* occ = &occlusion[p.i*2*n_dir];
            Float4 vdx(p.dx), vdy(p.dy), vkz(p.kz);
            for(int k=p.k0; k<p.k0+p.nk; k+=4) {
                Float4 cx(&ux[k], Alignment::unaligned), cy(&uy[k], Alignment::unaligned);
                Float4 ahead = compact_sigmoid(-(vdx*cx + vdy*cy), ahead_s).x();
                Float4 tube  = compact_sigmoid((vdx*cy - vdy*cx).abs() - tube_r, tube_s).x();
                (ahead*tube*vkz).update(occ+k, Alignment::unaligned);
            }
        }

        for(int ne: range(n_elem)) output(0, ne) = 0.f;
        for(int i: range(int(index.size()))) {
            const float* occ = &occlusion[i*2*n_dir];
            float* e = &exposure[i*n_dir];
            for(int k: range(n_dir)) e[k] = expf(-occlusion_strength*(occ[k] + occ[k+n_dir]));
            float score = 0.f;
            for(int r: range(n_rotation)) {
                float blocked = 1.f;
                for(int q: range(4)) blocked *= 1.f - e[r + q*n_rotation];
                score += 1.f - blocked;
            }
            output(0, index[i]) = score/n_rotation;
        }
    }

    virtual void propagate_deriv() override {
        VecArray pos_sens = cb_pos.sens;

        for(int i: range(int(index.size()))) {
            float s = sens(0, index[i]);
            const float* e = &exposure[i*n_dir];
            float* g = &d_occlusion[i*2*n_dir];
            for(int r: range(n_rotation)) {
                for(int q: range(4)) {
                    float others = 1.f;
                    for(int q2: range(4)) if(q2 != q) others *= 1.f - e[r + q2*n_rotation];
                    int k = r + q*n_rotation;
                    g[k] = g[k+n_dir] = -s * others * occlusion_strength * e[k] / n_rotation;
                }
            }
        }

        Float4 ahead_s(ahead_sharpness), tube_r(tube_radius), tube_s(tube_sharpness);
        for(const Pair& p: pairs) {
            const float* g = &d_occlusion[p.i*2*n_dir];
            Float4 vdx(p.dx), vdy(p.dy);
            Float4 sum_x, sum_y, sum_z;
            for(int k=p.k0; k<p.k0+p.nk; k+=4) {
                Float4 cx(&ux[k], Alignment::unaligned), cy(&uy[k], Alignment::unaligned);
                Float4 gk(g+k, Alignment::unaligned);
                Float4 cr    = vdx*cy - vdy*cx;
                auto   ahead = compact_sigmoid(-(vdx*cx + vdy*cy), ahead_s);
                auto   tube  = compact_sigmoid(cr.abs() - tube_r, tube_s);
                Float4 d_a   = -(ahead.y()*tube.x());                                    // d(ahead tube)/da
                Float4 d_cr  = ahead.x()*tube.y()*(cr < Float4()).ternary(Float4(-1.f), Float4(1.f));
                sum_x += gk*(d_a*cx + d_cr*cy);
                sum_y += gk*(d_a*cy - d_cr*cx);
                sum_z += gk*ahead.x()*tube.x();
            }
            float gx = p.kz*sum_x.sum_in_all_entries().x();
            float gy = p.kz*sum_y.sum_in_all_entries().x();
            float gz = p.d_kz*copysignf(1.f, p.dz)*sum_z.sum_in_all_entries().x();
            pos_sens(0, index[p.j]) += gx;  pos_sens(0, index[p.i]) -= gx;
            pos_sens(1, index[p.j]) += gy;  pos_sens(1, index[p.i]) -= gy;
            pos_sens(2, index[p.j]) += gz;  pos_sens(2, index[p.i]) -= gz;
        }
    }
};
static RegisterNodeType<Surface, 1> surface_node("surface");
