// Independent, slow reference for fresh, loop-free insertions. Run against
// a trusted local cache. No Classify, Graphflow plan, delta or packed rows.
#include "resident.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <limits>

struct Oracle {
    const Graph &q, &g;
    struct Plan {
        uint u, v, edge;
        std::vector<uint> order;
    };
    std::vector<Plan> plans;
    std::vector<uint> map;
    size_t count = 0;
    Oracle(const Graph &q, const Graph &g) : q(q), g(g), map(q.NumVertices(), NOT_EXIST) {
        for (uint u = 0; u < q.NumVertices(); ++u) {
            for (size_t i = 0; i < q.GetDegree(u); ++i) {
                uint v = q.GetNeighbors(u)[i];
                Plan p{u, v, q.GetNeighborLabels(u)[i], {u, v}};
                std::vector<bool> used(q.NumVertices());
                used[u] = used[v] = true;
                while (p.order.size() < q.NumVertices()) {
                    size_t high = 0;
                    uint best = NOT_EXIST;
                    for (uint a = 0; a < q.NumVertices(); ++a) {
                        if (used[a]) continue;
                        size_t score = 0;
                        for (auto b : q.GetNeighbors(a)) score += used[b];
                        if (score > high) {
                            high = score;
                            best = a;
                        }
                    }
                    if (!high) throw std::runtime_error("disconnected query");
                    used[best] = true;
                    p.order.push_back(best);
                }
                plans.push_back(std::move(p));
            }
        }
    }
    void walk(const Plan &p, uint depth) {
        if (depth == p.order.size()) {
            ++count;
            return;
        }
        uint u = p.order[depth];
        const auto &ns = q.GetNeighbors(u), &ls = q.GetNeighborLabels(u);
        size_t anchor = 0;
        while (map[ns.at(anchor)] == NOT_EXIST) ++anchor;
        uint from = map[ns[anchor]];
        const auto &ids = g.GetNeighbors(from), &edges = g.GetNeighborLabels(from);
        for (uint k = 0; k < ids.size() && count < UINT_MAX; ++k) {
            uint x = ids[k];
            if (edges[k] != ls[anchor] || g.GetVertexLabel(x) != q.GetVertexLabel(u)) continue;
            if (std::find(map.begin(), map.end(), x) != map.end()) continue;
            bool ok = true;
            for (size_t j = 0; j < ns.size(); ++j) {
                uint y = map[ns[j]];
                if (j == anchor || y == NOT_EXIST) continue;
                const auto &ys = g.GetNeighbors(x);
                auto pos = std::find(ys.begin(), ys.end(), y);
                if (pos == ys.end() || g.GetNeighborLabels(x)[pos-ys.begin()] != ls[j]) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            map[u] = x;
            walk(p, depth+1);
            map[u] = NOT_EXIST;
        }
    }
    bool match(const InsertUnit &e) {
        bool relevant = false;
        count = 0;
        for (const auto &p : plans) {
            if (e.label != p.edge || g.GetVertexLabel(e.id1) != q.GetVertexLabel(p.u)
                                  || g.GetVertexLabel(e.id2) != q.GetVertexLabel(p.v)) continue;
            relevant = true;
            map[p.u] = e.id1;
            map[p.v] = e.id2;
            walk(p, 2);
            map[p.u] = map[p.v] = NOT_EXIST;
        }
        return relevant;
    }
};

int main(int argc, char **argv) {
    if (argc != 5) return 2;
    Resident g;
    g.load(argv[1], std::stoull(argv[3]));
    Graph q;
    q.LoadFromFile(argv[2]);
    Oracle oracle(q, g);
    std::ofstream trace(argv[4]);
    if (!trace) return 3;
    size_t sum = 0, applied = 0, changed = 0;
    auto base = g.NumEdges();
    for (size_t i = 0; i < g.updates_vec_.size(); ++i) {
        const auto &e = g.updates_vec_[i];
        if (oracle.match(e)) {
            ++applied;
            changed += oracle.count != 0;
            sum += oracle.count;
            trace << i << ' ' << sum << " 0\n";
        }
        g.AddEdge(e.id1,e.id2,e.label);
    }
    if (g.NumEdges()!=base+g.updates_vec_.size()) return 4;
    std::cout << "input=" << g.updates_vec_.size() << " applied=" << applied << " changed=" << changed
              << " pos=" << sum << " final_all_edges=" << g.NumEdges() << std::endl;
}
