#pragma once

#include "cost.hpp"
#include "window.hpp"
#include "trial.hpp"
#include "arms.hpp"
#include "intersections.hpp"

namespace paracosm::safe_update {

// One worker owns this search state. Only borrowed branches share a frozen prefix.
struct Probe {
    const uint *support = nullptr;
    Helpers *pool = nullptr;
    size_t home = 0;
    unsigned level = 0;
    bool borrower = false;
    bool coarse = false;
    std::unique_ptr<JoinWindow> window;
    size_t joins = 0;
    bool joinWindow(std::span<const Step> plan, size_t d);
    const SearchCost *model = nullptr;
    size_t work = 0;
    // Soft local work limit for the alternative during calibration and use.
    // An aborted tally is discarded before crediting this anchor.
    size_t allowance = SIZE_MAX;
    bool shareWinner = false;
    ReadRows rows;
    const std::vector<Plan> &plans;
    const size_t cap;
    const std::vector<Directions> &routes;
    static constexpr uint none = Delta::none;
    struct Heads {
        uint *data;
        const uint *slots;
        uint &operator[](uint v) const { return data[slots ? slots[v] + 1u : v]; }
        const uint *address(uint v) const { return (slots ? slots : data) + v; }
    } head;
    const Delta::Link *links;
    const Delta::Run *runs;
    Path path{};
    const Tail *tails = nullptr;
    const Tail *alternativeTails = nullptr;
    const Tail *tail = nullptr;
    size_t prefix = 0;
    size_t total = 0;
    Probe(const Rows &rows, const std::vector<Plan> &plans, size_t cap,
          const std::vector<Directions> &routes, const Delta &delta, uint *heads)
        : rows(rows), plans(plans), cap(cap), routes(routes), head{heads, delta.sparse ? delta.scratch.get() : nullptr}, links(delta.links.get()), runs(delta.runs.get()) {
        if (!routes.empty())
            table.reset(new Entry[65536]);
    }
    const Intersections *index = nullptr;
    const Arms *arms = nullptr;
    const uint64_t *borrowedSums = nullptr;
    std::vector<uint64_t> sums;
    std::vector<uint> counts;
    std::vector<uint64_t> weighted;
    bool finishWeighted(uint bound, uint pending);
    bool foldTerminal(uint bound, uint pending);
    void moveCounts(size_t i, int direction) {
        if (!sums.empty())
            for (auto [s, value] : arms->events[i])
                sums[s] += uint64_t(value) * direction;
        if (!counts.empty()) {
            index->changes[2 * i].apply(counts.data(), weighted.data(), direction);
            index->changes[2 * i + 1].apply(counts.data(), weighted.data(), direction);
        }
    }
    void advance(size_t i) {
        moveCounts(i, 1);
        uint p = 2 * i;
        head[links[p + 1].to] = p;
        head[links[p].to] = p + 1;
    }
    // Any cached membership belongs to one frozen update. Clear the
    // keys before changing the incoming heads, retaining only capacity.
    // A busy hub otherwise pays for a linked-list walk for each back edge.
    // Cache up to 16 (vertex, label) lists per probe, for unlabelled
    // edges only. Larger lists use the usual sorted lookup and link scan.
    struct Hub {
        uint vertex = none, label = 0;
        size_t count = 0;
        std::vector<uint> slots;
        size_t home(uint w) const {
            return (uint64_t(w) * 11400714819323198485ull) >> (64 - std::countr_zero(slots.size()));
        }
    };
    mutable std::array<Hub, 16> hubs;
    mutable bool cached = false;
    void resetHubs() {
        if (havePairs) {
            for (auto &p : overlaps)
                p.a = none;
            havePairs = false;
        }
        if (cached) {
            for (auto &h : hubs)
                h.vertex = none;
            cached = false;
        }
    }
    bool inHub(uint u, uint v, uint label) const {
        auto &h = hubs[(u + 5 * label) % hubs.size()];
        if (h.vertex != u || h.label != label) {
            const auto *off = rows.offsets + u * rows.stride + label;
            size_t n = off[1] - off[0];
            for (uint p = head[u]; p != none; p = links[p].next)
                n += links[p].label == label;
            if (n > 32768) {
                auto list = rows.range(u, label);
                if (std::binary_search(list.begin(), list.end(), v))
                    return true;
                for (uint p = head[u]; p != none; p = links[p].next)
                    if (links[p].to == v)
                        return true;
                return false;
            }
            h.slots.assign(std::bit_ceil(2 * n), none);
            auto add = [&](uint w) {
                size_t i = h.home(w);
                while (h.slots[i] != none)
                    i = (i + 1) & (h.slots.size() - 1);
                h.slots[i] = w;
            };
            for (uint i = off[0]; i < off[1]; ++i)
                add(rows.targets[i]);
            for (uint p = head[u]; p != none; p = links[p].next)
                if (links[p].label == label)
                    add(links[p].to);
            h.count = n;
            h.label = label;
            h.vertex = u;
            cached = true;
        }
        size_t i = h.home(v);
        while (h.slots[i] != none) {
            if (h.slots[i] == v)
                return true;
            i = (i + 1) & (h.slots.size() - 1);
        }
        return false;
    }
    bool has(uint u, uint v, uint l, uint label) const {
        auto list = rows.candidates(u, label, l);
        if (list.size() >= 16 && work >= 128 && list.size() <= 32768 && rows.grouped() && !rows.edge_labels)
            return l == 0 && inHub(u, v, label);
        if (list.size() <= 12) {
            for (const uint &w : list)
                if (w == v)
                    return rows.edgeLabel(&w) == l;
        } else {
            auto it = std::lower_bound(list.begin(), list.end(), v);
            if (it != list.end() && *it == v)
                return rows.edgeLabel(&*it) == l;
        }
        for (uint p = head[u]; p != none; p = links[p].next)
            if (links[p].to == v)
                return links[p].edge == l;
        return false;
    }
    const uint *projected = nullptr;

    size_t leaf(const Step &step, size_t d) const;

    struct Overlap {
        uint a = none, b, label, na, nb, both;
    };
    mutable std::array<Overlap, 32> overlaps;
    mutable bool havePairs = false;

    size_t pairCount(const Step &x, const Step &y, size_t d) const;

    // One private table per worker. A fresh anchor, orientation or
    // borrowed range invalidates all entries before the first lookup.
    struct Memo { uint a, b; size_t count; };
    static constexpr size_t memoSize = 8192;
    std::array<Memo, memoSize> memo;
    std::array<uint8_t, memoSize> depths;
    // Avoid clearing the full table for small searches. On growth, old
    // entries remain valid (full key checked), but may become misses.
    size_t validSlots = 0;

    size_t cacheSlot(uint x, uint y, size_t tag);
    void factorLeaves(std::span<const Step> plan, size_t d);
    void foldArm(std::span<const Step> plan, size_t d);
    void extend(std::span<const Step> plan, size_t d);
    void expand(std::span<const Step> plan, size_t d);
    template<bool Simple = false>
    void scan(std::span<const Step> plan, size_t d, Required pivot,
              std::span<const uint> candidates, uint first);

    const Forest *forest = nullptr;
    size_t product(const Forest &tree, uint components);
    size_t excluded(uint u, const Step &middle, const Step &last) const;
    void countTree(size_t index);

    size_t browse(Branches &job);
    bool donate(std::span<const Step> plan, size_t d, Required pivot,
                std::span<const uint> candidates, size_t spent, size_t sampled);
    template<class Commit>
    void retire(Domains &domains, int team, Commit commit);

    // Join the two arms of a residual path at their common vertex.
    // Simple cycles only exclude the anchor. A suffix in a larger query
    // must also avoid all other vertices already bound by the prefix.
    struct Entry {
        uint mid, inner[4];
        int next;
    };
    std::unique_ptr<Entry[]> table;
    size_t used = 0;
    // A bit validates a bucket for this join. Only clear the bitmap.
    // Left-arm overflow falls back to DFS before a 16-bit index can wrap.
    std::array<uint16_t, 8192> heads;
    std::array<uint64_t, 128> occupied;
    uint walk[5]{};
    uint a, b;

    template <int N, bool Left, bool CheckPrefix, int D = 0> void arm(uint v, const uint *labels);
    template <int N, bool CheckPrefix> bool meet(const uint *labels);
    template <bool CheckPrefix>
    bool joinPath(size_t n, const Directions &route, uint left, uint right, size_t depth);

    uint degree(uint v, uint slot) const;
    bool adjacent(uint u, uint v, uint slot) const;
    bool across(uint u, uint v, uint slot) const;
    bool ordered(const EdgeRuns::BoundStep *step, uint &budget);
    template <bool sample = false> void typedDfs(uint32_t bound, uint32_t pending);
    size_t typedSearch(const InsertUnit &e);

    struct Start { unsigned index; bool reverse; };
    using Dispatch = std::array<std::vector<Start>, 256>;
    const Dispatch *dispatch = nullptr;
    const Plan *alternative = nullptr;
    Trial *trials = nullptr;
    // The low/high halves mark at least one/two neighbours per label.
    // Check the immutable rows first, then only links visible to this
    // worker. Passing is necessary, but DFS still checks every constraint.
    bool fits(uint v, uint32_t need) const {
        uint32_t have = rows.masks[v];
        if (rows.runs)
            return (have & need) == need;
        if ((have & need) == need)
            return true;
        for (uint p = head[v]; p != none; p = links[p].next) {
            uint32_t bit = 1u << links[p].label;
            have |= bit | ((have & bit) << 16);
        }
        return (have & need) == need;
    }
    size_t groupedSearch(const InsertUnit &edge) {
        total = 0;
        auto key = rows.labels[edge.id1] * 16 + rows.labels[edge.id2];
        for (auto [index, reverse] : (*dispatch)[key]) {
            if (total >= cap)
                break;
            path[0] = reverse ? edge.id2 : edge.id1;
            path[1] = reverse ? edge.id1 : edge.id2;
            if (rows.masks && (!fits(path[0], plans[index][0].need) ||
                               !fits(path[1], plans[index][1].need)))
                continue;
            if (support && (!(support[path[0]] & plans[index][0].role) ||
                            !(support[path[1]] & plans[index][1].role)))
                continue;
            if (forest) {
                countTree(index);
                continue;
            }
            tail = tails ? tails + index : nullptr;
            validSlots = 0;
            if (!alternative || alternative[index].empty()) {
                extend(plans[index], 2);
                continue;
            }
            auto run = [&](bool other) {
                if (alternativeTails)
                    tail = (other ? alternativeTails : tails) + index;
                extend(other ? alternative[index] : plans[index], 2);
            };
            auto &trial = trials[index];
            // Compare the same prefix. A different insertion may have
            // orders of magnitude more fanout, even on the same anchor.
            if (support || model) {
                const auto started = work;
                const size_t sampleBudget = model ?
                    std::clamp<size_t>(model->handoff * 128, 1u << 19, 1u << 21) : 0;
                auto measure = [&](bool other, size_t budget) {
                    // Reset plan-local caches on every retry. All probes see
                    // exactly the same immutable prefix until we return.
                    // Helpers join before return. Their partial matches
                    // are part of the same private tally, not published.
                    validSlots = 0;
                    work = started;
                    allowance = started + std::min(budget, SIZE_MAX - started);
                    // Training never borrows. For a later traversal,
                    // accept the current order once idle peers take work.
                    shareWinner = model && budget > sampleBudget;
                    run(other);
                    shareWinner = false;
                    const bool complete = allowance == SIZE_MAX;
                    allowance = SIZE_MAX;
                    return complete ? std::min(budget, work - started) : work - started;
                };
                if (model) {
                    trial.budgeted(total, cap, sampleBudget, measure);
                } else {
                    trial.paired(total, cap, [&](bool other, bool warmup) {
                        const size_t budget = warmup && other ? 65536 : SIZE_MAX;
                        return measure(other, budget) <= budget;
                    });
                }
                continue;
            }
            trial.alternating(run);
        }
        return total;
    }

    size_t search(const InsertUnit &edge) {
        if (runs)
            return typedSearch(edge);
        total = 0;
        // Fix the anchor in the mapping, without inserting it. In an
        // injective match no other query edge can use that same pair.
        for (size_t i = 0; i < plans.size(); ++i) {
            const auto &plan = plans[i];
            if (plan[1].back.front().edge != edge.label)
                continue;
            for (int flip = 0; flip < 2 && total < cap; ++flip) {
                path[0] = flip ? edge.id2 : edge.id1;
                path[1] = flip ? edge.id1 : edge.id2;
                if (rows.labels[path[0]] != plan[0].label ||
                    rows.labels[path[1]] != plan[1].label)
                    continue;
                if (support && (!(support[path[0]] & plan[0].role) ||
                                !(support[path[1]] & plan[1].role)))
                    continue;
                if (rows.runs && (!fits(path[0], plan[0].need) || !fits(path[1], plan[1].need)))
                    continue;
                if (forest) {
                    countTree(i);
                    continue;
                }
                if (routes.empty() || !joinPath<false>(plan.size() - 2, routes[i], path[0], path[1], 0))
                    extend(plan, 2);
            }
        }
        return total;
    }
};

} // namespace paracosm::safe_update

#include "forest.inl"
#include "leaf.inl"
#include "window.inl"
#include "dfs.inl"
#include "steal.inl"
#include "cycle.inl"
#include "terminal.inl"
#include "typed.inl"
