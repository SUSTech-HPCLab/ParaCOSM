// Directly exercise the planner on small graphs. Production payoff
// thresholds are deliberately bypassed, all counting code is shared.
#include "core/inter_executor/safe_update/replay.hpp"
#include "core/inter_executor/safe_update/quotient.hpp"
#include <random>

namespace {
using namespace paracosm::safe_update;
struct EdgeSpec {
    uint a, b, type;
};

void require(bool value, const char *message) {
    if (!value)
        throw std::logic_error(message);
}

void check(const std::vector<EdgeSpec> &pattern, uint moving, unsigned seed, uint overlap = 0,
           bool bridge = false, bool sparse = false, bool pivot = false, bool triple = false,
           bool reused = false, bool messagesOnly = false) {
    Graph q, g;
    std::mt19937 random(seed);
    uint roles = 0;
    for (auto [a, b, t] : pattern)
        roles = std::max(roles, std::max(a, b) + 1);
    const uint width = sparse ? 31 : messagesOnly ? 2 : 3;
    const uint n = width * roles;
    for (uint i = 0; i < roles; ++i)
        q.AddVertex(i, 0);
    for (uint v = 0; v < n; ++v)
        g.AddVertex(v, 0);
    std::vector<std::vector<uint>> edges(n, std::vector<uint>(n));
    std::vector<EdgeSpec> updates;
    for (auto [a, b, t] : pattern) {
        q.AddEdge(a, b, t);
        for (uint u = 0; u < width; ++u) {
            for (uint v = 0; v < width; ++v) {
                if (u != v && (sparse || random() % 3 == 0))
                    continue;
                const uint x = a * width + u, y = b * width + v;
                if ((moving & (1u << t)) && (u == v || random() % 2))
                    updates.push_back({x, y, t});
                else {
                    g.AddEdge(x, y, t);
                    edges[x][y] = edges[y][x] = t;
                }
            }
        }
    }
    std::shuffle(updates.begin(), updates.end(), random);
    EdgeRuns types(g, q, true);
    types.compile({}, moving);
    std::vector<std::vector<uint>> adj(n);
    for (uint x = 0; x < n; ++x)
        adj[x] = g.GetNeighbors(x);
    Rows rows(g, q, false, 4, true, nullptr, &types);
    rows.buildBlock(0, adj);
    for (uint x = 0; x < n; ++x) {
        uint bit = 1u << (x / width);
        rows.masks[x] = (bit & overlap) ? overlap : bit;
        types.conflict[x / width] = rows.masks[x];
    }

    const size_t m = updates.size(), band = (m + 2) / 3;
    Delta delta(n, m);
    std::fill_n(delta.scratch.get(), n, Delta::none);
    std::vector<std::vector<uint>> heads;
    for (size_t j = 0; j < m; ++j) {
        if (j && j % band == 0)
            heads.emplace_back(delta.scratch.get(), delta.scratch.get() + n);
        auto [x, y, t] = updates[j];
        delta.links[2 * j] = {y, t, delta.scratch[x], 0};
        delta.links[2 * j + 1] = {x, t, delta.scratch[y], 0};
        delta.scratch[x] = 2 * j;
        delta.scratch[y] = 2 * j + 1;
    }
    for (auto &h : heads)
        delta.seeds.push_back(h.data());

    // Enumerate injective embeddings after each accepted insertion.
    std::vector<uint> path(roles);
    std::vector<bool> used(n);
    auto count = [&](auto &&self, uint i) -> size_t {
        if (i == roles)
            return 1;
        size_t sum = 0;
        for (uint v = 0; v < n; ++v) {
            if (used[v] || !(rows.masks[v] & (1u << i)))
                continue;
            bool good = true;
            for (auto [a, b, t] : pattern) {
                if (a == i && b < i && edges[v][path[b]] != t)
                    good = false;
                if (b == i && a < i && edges[v][path[a]] != t)
                    good = false;
            }
            if (good) {
                used[v] = true;
                path[i] = v;
                sum += self(self, i + 1);
                used[v] = false;
            }
        }
        return sum;
    };
    std::vector<size_t> truth;
    auto last = count(count, 0);
    for (auto [x, y, t] : updates) {
        edges[x][y] = edges[y][x] = t;
        size_t total = count(count, 0);
        truth.push_back(total - last);
        last = total;
    }
    require(last != 0, "empty test");
    // The projected join must preserve each insertion, even if the
    // same edge feeds multiple factors or two roles share a domain.
    if (seed == 1 || messagesOnly) {
        Quotient messages;
        require(messages.prepareMessages(rows, delta, m, 4), "message preparation failed");
        // Exercise two teams on tiny cases without requiring 16 CPUs.
        if (seed % 2 && messages.terms.size() > 1)
            messages.partitions = 2;
        for (size_t cap : {size_t{7}, SIZE_MAX}) {
            std::vector<SmallBindings::Wide> result(m);
            std::vector<size_t> jobs(4);
            std::atomic_bool stop{true};
            auto run = [&] {
                return messages.runMessages(rows, delta, m, cap, stop, result.data(), jobs, [](size_t) {});
            };
            require(!run(), "cancelled replay published results");
            stop = false;
            require(run(), "message replay rejected");
            require(std::accumulate(jobs.begin(), jobs.end(), size_t{}) == m, "wrong result coverage");
            for (size_t j = 0; j < m; ++j)
                require(result[j] == std::min(cap, truth[j]), "projected delta disagrees with exhaustive count");
        }
    }
    if (messagesOnly)
        return;
    Quotient denied;
    require(!denied.prepareBlocks(rows, delta, m, 4, 1), "one-byte workspace accepted");
    Quotient plan;
    require(plan.prepareBlocks(rows, delta, m, 4), "blocked plan failed");
    require(plan.blocks && plan.eliminated && plan.workspace && plan.workspace <= (size_t{2} << 30),
            "missing blocks or invalid workspace charge");
    if (reused)
        require(plan.reusedFactors, "missing shared boundary marginal");
    if (bridge)
        require(plan.bridges && plan.lifted, "bridge did not lift the changing core");

    if (triple)
        require(plan.projected, "missing three-endpoint factor");
    if (pivot) {
        require(plan.terms.size() == 1, "unexpected overlapping columns");
        // Reorient deliberately even though this toy graph does not
        // trigger the high fanout threshold. The pivot is role 2.
        auto &tree = plan.terms.front();
        uint target = 0;
        while (target < tree.size && tree.nodes[target].roles != (1u << 4))
            ++target;
        require(target < tree.size && plan.reroot(types, tree, target) && tree.pivotSide != Quotient::limit,
                "missing interior separator");
    }

    // Force restoration at every boundary even on these tiny streams.
    plan.schedule.clear();
    const size_t parts = heads.size() + 1;
    for (size_t i = 0; i < plan.terms.size(); ++i)
        for (size_t p = 0; p < parts; ++p)
            plan.schedule.push_back({i, p, parts, 1});
    for (size_t cap : {size_t{7}, SIZE_MAX}) {
        plan.workers = cap == 7 ? 1 : 4;
        std::vector<size_t> counts(m), jobs(plan.workers);
        std::atomic_bool stop{false};
        require(plan.run(rows, delta, m, band, cap, stop, counts.data(), jobs, [](size_t) {}) == m,
                "incomplete replay");
        for (size_t j = 0; j < m; ++j)
            require(counts[j] == std::min(cap, truth[j]), "incorrect per-update multiplicity");
    }
}
} // namespace

int main() {
    // In these graphs every vertex can play every role. Edges may
    // activate both directions and many factors in the same insertion.
    std::mt19937 random(9127);
    for (unsigned seed = 1; seed <= 40; ++seed) {
        const uint roles = 3 + seed % 4;
        std::vector<EdgeSpec> pattern;
        for (uint i = 1; i < roles; ++i)
            for (uint j = 0; j < i; ++j)
                if (j + 1 == i || random() % 3 == 0)
                    pattern.push_back({j, i, uint(1 + random() % 2)});
        check(pattern, 6, seed, (1u << roles) - 1, false, false, false, false, false, true);
    }
    for (unsigned seed = 1; seed <= 12; ++seed) {
        for (uint length = 3; length <= 7; ++length) {
            std::vector<EdgeSpec> ring{{0, length, 2}};
            for (uint i = 0; i < length; ++i)
                ring.push_back({i, (i + 1) % length, 1});
            check(ring, 1u << 2, seed);
            if (length == 4)
                check(ring, 1u << 2, seed, (1u << 1) | (1u << 3));
            if ((length == 5 || length == 7) && seed == 1)
                check(ring, 1u << 2, seed, 0, false, true);
        }
        // Distinct and identified leaves share one static marginal.
        check({{0, 1, 1}, {1, 2, 1}, {2, 0, 1}, {0, 3, 2}, {0, 4, 2}}, 1u << 2, seed, (1u << 3) | (1u << 4),
              false, false, false, false, true);
        // Parallel full paths, an optional outer factor, and a
        // mutable third endpoint. Both directions share types.
        check({{0, 3, 1},
               {1, 3, 2},
               {2, 3, 3},
               {0, 4, 1},
               {1, 4, 2},
               {2, 4, 3},
               {0, 5, 1},
               {1, 5, 2},
               {0, 6, 4}},
              (1u << 1) | (1u << 2) | (1u << 3), seed, 0, false, false, false, true);
        check({{0, 3, 1},
               {1, 3, 1},
               {2, 3, 3},
               {0, 4, 1},
               {1, 4, 1},
               {2, 4, 3},
               {2, 5, 1},
               {0, 6, 4},
               {0, 1, 5}},
              (1u << 1) | (1u << 3), seed, 3, false, false, false, true);
        check({{0, 3, 1}, {1, 3, 2}, {2, 3, 3}, {0, 4, 1}, {1, 4, 2}, {2, 5, 3}, {1, 5, 2}, {0, 6, 4}},
              (1u << 1) | (1u << 2) | (1u << 3), seed, 0, false, false, false, true);
        // Identical endpoint domains and interchangeable slots.
        check({{0, 3, 1},
               {1, 3, 1},
               {2, 3, 3},
               {0, 4, 1},
               {1, 4, 1},
               {2, 4, 3},
               {0, 5, 1},
               {1, 5, 1},
               {2, 6, 4}},
              (1u << 1) | (1u << 3), seed, 3, false, false, false, true);
        // Two changing arms and a shared edge type on both sides
        // of a static triangle. One endpoint feeds a changing cycle.
        check({{0, 1, 1},
               {0, 2, 2},
               {1, 2, 2},
               {0, 3, 3},
               {1, 4, 4},
               {1, 5, 3},
               {4, 5, 5},
               {1, 6, 3},
               {4, 6, 5}},
              (1u << 3) | (1u << 5), seed, 0, true);
        check({{0, 1, 1}, {0, 2, 2}, {1, 2, 3}, {0, 3, 2}, {1, 3, 3}, {2, 4, 4}, {4, 5, 2}, {0, 6, 5}},
              (1u << 2) | (1u << 3) | (1u << 4), seed, 0, false, false, true);
        check({{0, 1, 1}, {0, 2, 1}, {1, 2, 2}, {0, 3, 3}, {1, 4, 3}, {3, 4, 4}, {0, 5, 1}}, 1u << 3, seed);
    }
}
