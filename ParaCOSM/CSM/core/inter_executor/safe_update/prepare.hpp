#pragma once

#include "probe.hpp"
#include "quotient.hpp"
#include "matching_executor/indexed_matching.h"

namespace paracosm::safe_update {

// Input checks, search plans and stable classification precede delta construction.
struct StreamInfo {
    bool labelled;
    uint64_t inputTypes;
};

inline StreamInfo validateStream(const Graph &graph, bool parallel, size_t threads) {
    const auto &stream = graph.updates_vec_;
    // Validate the stream once, including the edge-label summary used
    // by Rows. Never dereference an invalid endpoint, even on a bad stream.
    bool invalid = false, missing = false, loops = false, labelled = false;
    uint64_t inputTypes = 0;
    const auto nv = graph.NumVertices();
    const auto &vertex_labels = graph.vlabels_;
#pragma omp parallel for if(parallel && stream.size() >= 8192) num_threads(threads) schedule(static) reduction(|| : invalid, missing, loops, labelled) reduction(| : inputTypes)
    for (size_t i = 0; i < stream.size(); ++i) {
        const auto &e = stream[i];
        if (e.type != 'e' || !e.is_add) {
            invalid = true;
            continue;
        }
        if (e.id1 >= nv || e.id2 >= nv || vertex_labels[e.id1] == NOT_EXIST || vertex_labels[e.id2] == NOT_EXIST)
            missing = true;
        loops |= e.id1 == e.id2;
        labelled |= e.label != 0;
        inputTypes |= uint64_t{1} << (e.label & 63);
    }
    if (invalid)
        throw std::invalid_argument("safe modes require edge insertions");
    if (missing)
        throw std::invalid_argument("missing endpoint in insertion stream");
    if (parallel && loops)
        throw std::invalid_argument("safe_parallel requires a loop-free insertion stream");
    return {labelled, inputTypes};
}

struct PreparedQuery {
    SearchCost cost;
    std::unique_ptr<Separator> separator;
    std::unique_ptr<Quotient> quotient;
    Orders orders;
    std::vector<Plan> plans, alternatives;
    std::vector<Directions> routes;
    std::vector<Tail> tails, alternativeTails;
    std::vector<Forest> forest;
    std::unique_ptr<Intersections> intersections;
    std::unique_ptr<Arms> arms;
    std::vector<uint> priority;
    Probe::Dispatch dispatch;
    std::unique_ptr<Trial[]> trials;
    bool indexed;

    PreparedQuery(const Graph &query, const Orders &original, const Rows &rows, const EdgeRuns &types)
        : orders(original) {
        // Keep the leaf factorization's original core order. A pendant
        // path can look small to the component heuristic even when it
        // opens a large product before the cyclic constraints are bound.
        bool closeCycles = query.NumEdges() > query.NumVertices() && rows.grouped() && !rows.edge_labels;
        for (uint v = 0; closeCycles && v < query.NumVertices(); ++v)
            closeCycles = query.GetDegree(v) >= 2;
        if (closeCycles)
            for (auto &order : orders)
                closeComponents(query, order);
        plans = makePlans(query, orders);
        const bool grouped = rows.grouped() && !rows.edge_labels;
        if (grouped)
            for (size_t i = 0; i < plans.size(); ++i)
                orderLeaves(plans[i], query, orders[i]);
        routes = cyclePaths(query, rows, original);
        if (closeCycles)
            for (const auto &order : orders)
                tails.push_back(findTail(query, order, rows.stride - 1));
        indexed = grouped && routes.empty();
        if (indexed) {
            prepareDispatch(rows);
            if (!rows.masks)
                prepareAlternatives(query, rows);
        }
        if (rows.runs && types.vl != 1)
            markTypedRequirements(types);
    }

    const char *kernel() const {
        if (quotient && quotient->streaming)
            return "messages";
        if (quotient)
            return quotient->cycles ? "cyclic_quotient" : "quotient";
        if (separator)
            return "separator";
        return routes.empty() ? "dfs" : "cycle";
    }

    // A few complete or clipped tree expansions distinguish plans
    // dominated by a late Cartesian product from cheap anchored scans.
    // Use the union solely to estimate work. Do not publish any tally.
    uint64_t projectedWork(const Rows &rows, const Delta &delta, const uint *support,
                           size_t n, size_t threads) const {
        const size_t samples = std::min<size_t>(n, 128);
        constexpr size_t limit = 32768;
        uint64_t sum = 0;
#pragma omp parallel num_threads(std::min<size_t>(threads, 8)) reduction(+ : sum)
        {
            Probe scout(rows, plans, SIZE_MAX, routes, delta, delta.scratch.get());
            scout.head.slots = nullptr;
            scout.support = support;
            scout.allowance = limit;
#pragma omp for schedule(dynamic, 4)
            for (size_t s = 0; s < samples; ++s) {
                const auto *edge = delta.links.get() + 2 * (s * n / samples);
                uint x = edge[1].to, y = edge[0].to;
                scout.work = scout.total = 0;
                for (auto [i, flip] : dispatch[rows.labels[x] * 16 + rows.labels[y]]) {
                    scout.path[0] = flip ? y : x;
                    scout.path[1] = flip ? x : y;
                    if (support && (!(support[scout.path[0]] & plans[i][0].role) ||
                                    !(support[scout.path[1]] & plans[i][1].role)))
                        continue;
                    scout.validSlots = 0;
                    scout.extend(plans[i], 2);
                    if (scout.work > limit)
                        break;
                }
                sum += std::min(scout.work, limit);
                scout.resetHubs();
            }
        }
        return sum * n / samples;
    }

    // When the first two levels are very narrow, a late hub can still
    // dominate. Spend at most 128 short ordered walks on the union
    // graph. This estimates build payoff only: discard every count.
    size_t sampleTail(const Rows &rows, const Delta &delta, size_t n, uint budget = 2048,
                      bool adaptive = false) const {
        const auto &types = *rows.runs;
        Probe scout(rows, plans, SIZE_MAX, routes, delta, delta.scratch.get());
        scout.head.slots = nullptr; // scratch is vertex-indexed even on sparse streams
        size_t spent = 0, samples = 0, walks = 0;
        for (size_t j = 0; j < n && walks < 128; j += (n + 127) / 128) {
            ++samples;
            const auto *link = delta.links.get() + 2 * j;
            for (size_t i = 0; i < types.anchors.size() && walks < 128; ++i) {
                auto [a, b] = types.anchors[i];
                if (types.edge[types.roles[a].slot[b]] != link->edge || types.compiled[i].empty())
                    continue;
                for (uint d = 0; d < 2 && walks < 128; ++d) {
                    uint x = link[d].to, y = link[d ^ 1].to;
                    if (!(rows.masks[x] & (1u << a)) || !(rows.masks[y] & (1u << b)))
                        continue;
                    ++walks;
                    scout.path[a] = x;
                    scout.path[b] = y;
                    scout.total = 0;
                    uint left = budget;
                    if (adaptive) {
                        scout.work = 0;
                        scout.allowance = budget;
                        const uint bound = (1u << a) | (1u << b);
                        scout.typedDfs<true>(bound, types.all ^ bound);
                        spent += std::min<size_t>(scout.work, budget);
                    } else {
                        spent += scout.ordered(types.compiled[i].data(), left) ? budget - left : budget;
                    }
                }
            }
        }
        return spent * n / samples;
    }

    void prepareTyped(const Rows &rows, const Delta &delta, size_t n, size_t band, size_t threads,
                      bool modeled) {
        intersections = std::make_unique<Intersections>();
        intersections->collect(rows, *rows.runs, threads);
        if (modeled && n >= 8192 && n <= (1u << 22) && cost.peak > 2 && cost.visits < 2 * (rows.vertices + n) &&
            std::popcount(rows.runs->all) <= int(Quotient::limit)) {
            // A clipped late expansion can overstate a rare hub.
            // Require enough work for a full cache line per scanned
            // row plus the cost of building and restoring columns.
            const auto estimate = sampleTail(rows, delta, n);
            if (estimate >= 64 * (rows.vertices + n))
                cost.visits = estimate;
        }
        // An empty separator is one binding. A costly typed forest
        // or cyclic join can still benefit without a rare role.
        if (modeled && (intersections->small || cost.visits >= 2 * (rows.vertices + n))) {
            cost.refine(rows, delta, *intersections, n, threads);
            if (cost.visits) {
                separator = std::make_unique<Separator>();
                if (separator->prepare(*intersections, rows, delta, n, threads, cost.visits))
                    return;
                separator.reset();
                quotient = std::make_unique<Quotient>();
                if (quotient->prepare(*intersections, rows, delta, n, threads, cost.visits))
                    return;
                quotient.reset();
            }
        }
        // Test the adaptive DFS as well: a clipped static order can miss
        // cheap sibling and component factorizations. Only invest in
        // blocks if both orders still indicate expensive replay.
        if (modeled && Quotient::worthBlocking(*rows.runs, n, rows.vertices, cost.visits) &&
            sampleTail(rows, delta, n, 16384, true) >= 4096 * n &&
            sampleTail(rows, delta, n, 16384) >= 4096 * n) {
            quotient = std::make_unique<Quotient>();
            if (quotient->prepareBlocks(rows, delta, n, threads))
                return;
            quotient.reset();
        }
        // Materializing intermediate changes takes several passes over
        // the graph. Reserve this fallback for severe anchored expansion.
        if (modeled && cost.visits >= 128 * (rows.vertices + n) && n >= 8192 &&
            std::popcount(rows.runs->all) <= int(Quotient::limit)) {
            quotient = std::make_unique<Quotient>();
            if (quotient->prepareMessages(rows, delta, n, threads))
                return;
            quotient.reset();
        }
        intersections->build(rows, delta, n, band, threads);
    }

    // Extract suffixes only after orderLeaves has settled each plan.
    // Each endpoint and each prefix exclusion uses that order's indices.
    void prepareRings(const Graph &q, const Rows &rows) {
        auto suffixes = [&](const std::vector<Plan> &input, std::vector<Tail> &output) {
            output.clear();
            for (const auto &steps : input) {
                std::vector<uint> order;
                for (const auto &s : steps)
                    order.push_back(std::countr_zero(s.role));
                output.push_back(order.empty() ? Tail{} : findTail(q, order, rows.stride - 1));
            }
        };
        suffixes(plans, tails);
        suffixes(alternatives, alternativeTails);
    }

private:
    static void markRequirements(Plan &steps) {
        // The anchor itself has not been published. Exclude it from
        // the required labels for both orders.
        for (size_t j = 2; j < steps.size(); ++j) {
            if (steps[j].label >= 16)
                continue;
            for (auto req : steps[j].back) {
                if (steps[req.parent].label < 16) {
                    auto &need = steps[j].need;
                    const auto bit = 1u << steps[req.parent].label;
                    need |= bit | ((need & bit) << 16);
                }
                auto &mask = steps[req.parent].need;
                uint32_t bit = 1u << steps[j].label;
                mask |= bit | ((mask & bit) << 16);
            }
        }
    }

    void prepareDispatch(const Rows &rows) {
        // Include both orientations even if endpoint labels coincide.
        for (uint i = 0; i < plans.size(); ++i) {
            prepareSuffixes(plans[i], !rows.masks, rows.vertices <= (1u << 21));
            markRequirements(plans[i]);
            auto a = plans[i][0].label, b = plans[i][1].label;
            if (a < 16 && b < 16) {
                dispatch[16 * a + b].push_back({i, false});
                dispatch[16 * b + a].push_back({i, true});
            }
        }
    }

public:
    void prepareAlternatives(const Graph &query, const Rows &rows) {
        if (query.NumVertices() < 6 || query.NumVertices() > 12)
            return;
        auto other = orders;
        for (auto &order : other)
            orderByWidth(query, order, rows.vertices <= (1u << 21) ? 3 : 2);
        if (other != orders) {
            alternatives = makePlans(query, other);
            trials.reset(new Trial[orders.size()]);
            for (size_t i = 0; i < other.size(); ++i) {
                if (other[i] == orders[i]) {
                    alternatives[i].clear();
                    continue;
                }
                orderLeaves(alternatives[i], query, other[i]);
                prepareSuffixes(alternatives[i], !rows.masks, rows.vertices <= (1u << 21));
                if (rows.masks)
                    markRequirements(alternatives[i]);
            }
            if (!tails.empty())
                prepareRings(query, rows);
        }
    }

private:
    void markTypedRequirements(const EdgeRuns &types) {
        // Necessary per-vertex requirements. Include the anchor because
        // typed masks summarize the base plus the entire insertion stream.
        for (auto &plan : plans)
            for (auto &step : plan)
                for (auto b : step.back) {
                    auto mark = [&](Step &x, const Step &y) {
                        const auto bit = 1u << (types.code(x.label, y.label, b.edge) - 1);
                        x.need |= bit | ((x.need & bit) << 16);
                    };
                    mark(step, plan[b.parent]);
                    mark(plan[b.parent], step);
                }
    }
};

inline std::vector<uint> selectUpdates(const Graph &data, const std::vector<std::vector<uint>> &adj,
                                       matching &engine, const Rows &rows, const EdgeRuns &types,
                                       bool projected, size_t threads) {
    const auto &stream = data.updates_vec_;
    const auto &vertex_labels = data.vlabels_;
    const auto* indexed = dynamic_cast<const IndexedMatching*>(&engine);
    auto safeEdge = [&](uint u, uint v, uint e) {
        return indexed ? indexed->SafeClassify(u, v, e) : engine.Classify(u, v, e);
    };
    // All single-edge-label classifications depend only on the two
    // vertex labels. Use Classify itself to fill this small truth table.
    std::array<uint, 16> representative{};
    uint8_t safe_pair[16][16]{};
    const bool memoize = rows.grouped() && !rows.edge_labels;
    if (memoize) {
        size_t missing = rows.stride - 1;
        representative.fill(NOT_EXIST);
        for (uint v = 0; v < rows.vertices && missing; ++v) {
            const auto label = rows.labels[v];
            if (label < 16 && vertex_labels[v] != NOT_EXIST && representative[label] == NOT_EXIST) {
                representative[label] = v;
                --missing;
            }
        }
        for (size_t a = 0; a + 1 < rows.stride; ++a)
            for (size_t b = 0; b + 1 < rows.stride; ++b)
                if (representative[a] != NOT_EXIST && representative[b] != NOT_EXIST)
                    safe_pair[a][b] = safeEdge(representative[a], representative[b], 0);
    }
    std::vector<uint> selected;
    selected.reserve(stream.size());
    // Keep filtered positions in disjoint stream slices. Concatenating
    // them by slice preserves order even when tasks finish out of order.
    constexpr size_t batch = 2048;
    const size_t slices = (stream.size() + batch - 1) / batch;
    std::vector<size_t> sizes(slices);
    std::unique_ptr<uint[]> candidates(new uint[stream.size()]);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (size_t k = 0; k < slices; ++k) {
        size_t n = 0;
        for (size_t i = k * batch; i < std::min(stream.size(), (k + 1) * batch); ++i) {
#if defined(__GNUC__) || defined(__clang__)
            if (memoize && !projected && i + 24 < stream.size())
                __builtin_prefetch(adj[stream[i + 24].id1].data());
#endif
            const auto &e = stream[i];
            const bool safe =
                memoize ? safe_pair[rows.labels[e.id1]][rows.labels[e.id2]]
                        : rows.runs ? !types.code(vertex_labels[e.id1], vertex_labels[e.id2], e.label)
                                    : safeEdge(e.id1, e.id2, e.label);
            if (!safe) {
                const auto &ns = adj[e.id1];
                if (!std::binary_search(ns.begin(), ns.end(), e.id2))
                    candidates[k * batch + n++] = i;
            }
        }
        sizes[k] = n;
    }
    for (size_t k = 0; k < slices; ++k) {
        auto p = candidates.get() + k * batch;
        selected.insert(selected.end(), p, p + sizes[k]);
    }
    return selected;
}

} // namespace paracosm::safe_update
