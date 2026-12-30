#pragma once

#include "probe.hpp"

namespace paracosm::safe_update {

// The band size, queue grain and replay heads share one layout for the whole call.
struct ReplayLayout {
    static constexpr size_t huge = (2u << 20) / sizeof(uint);
    const bool bidirectional, sparse;
    const size_t grain, band, headCount;
    const bool preTouch;
    size_t pitch;
    std::unique_ptr<uint[]> arena;
    uint *heads;

    ReplayLayout(Delta &delta, size_t vertices, size_t updates, size_t threads, bool compact, bool fine = false)
        : bidirectional(threads >= 24 && compact), sparse(updates < vertices / 16),
          grain(fine ? 2 : threads >= 24 ? 8 : 16),
          band(bandSize(updates, threads, bidirectional, grain)),
          headCount(sparse ? 2 * updates + 1 : vertices),
          preTouch(!sparse && updates > 4 * band && headCount >= (1u << 20) / 4) {
        delta.sparse = sparse;
        if (updates > band) {
            const size_t n = (updates - 1) / band;
            if (headCount > std::numeric_limits<size_t>::max() / sizeof(uint) / n)
                throw std::length_error("partition heads");
            delta.snapshots.reset(new uint[n * headCount]);
            if (preTouch)
                largePages(delta.snapshots.get(), n * headCount);
            for (size_t k = 0; k < n; ++k)
                delta.seeds.push_back(delta.snapshots.get() + k * headCount);
            if (delta.sparse)
                std::fill_n(delta.snapshots.get(), n * headCount, Delta::none);
        }
        // One allocation, disjoint first-touch slices. No worker needs to
        // initialize its slice until it acquires its first nonempty partition.
        // Avoid splitting a huge page between first-touch owners. Keep the
        // original cache-line layout for small per-worker arrays.
        const size_t alignment = headCount >= huge / 2 ? huge : 16;
        pitch = (headCount + alignment - 1) / alignment * alignment;
        const size_t limit = std::numeric_limits<size_t>::max() / sizeof(uint);
        if (pitch && threads > (limit - alignment) / pitch)
            throw std::length_error("worker heads");
        const size_t capacity = pitch * threads + alignment;
        arena.reset(new uint[capacity]);
        void *base = arena.get();
        size_t bytes = capacity * sizeof(uint);
        heads = static_cast<uint *>(std::align(alignment * sizeof(uint), pitch * threads * sizeof(uint),
                                               base, bytes));
        largePages(heads, pitch * threads);
    }

private:
    static size_t bandSize(size_t updates, size_t threads, bool bidirectional, size_t grain) {
        // Bound shared storage to at most eight head arrays. Give each partition
        // several workers and keep the start aligned to the queue grain.
        const size_t parts = bidirectional ? 2 : std::clamp<size_t>(threads / 4, 1, 8);
        return std::max<size_t>(8192, ((updates + parts * grain - 1) / (parts * grain)) * grain);
    }
};

// Give the first few claims of each partition to high-degree pairs.
// Most claims retain stream order, bounding extra replay. Permute only
// within a partition: restoreBoundary, cancellation and physical writes
// still refer to the original insertion positions.
inline std::vector<uint> prioritize(const Rows &rows, const Delta &delta, const ReplayLayout &layout,
                                    size_t n, size_t threads) {
    const size_t chunks = (n + layout.grain - 1) / layout.grain;
    const size_t width = layout.band / layout.grain;
    const size_t lanes = delta.seeds.size() + 1;
    std::vector<uint> order(chunks);
#pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t lane = 0; lane < lanes; ++lane) {
        const size_t first = lane * width, past = std::min(first + width, chunks);
        std::vector<std::pair<uint64_t, uint>> weights;
        weights.reserve(past - first);
        for (size_t k = first; k < past; ++k) {
            uint64_t peak = 0;
            for (size_t i = k * layout.grain; i < std::min(n, (k + 1) * layout.grain); ++i) {
                const auto *edge = delta.links.get() + 2 * i;
                uint64_t a = rows.data.GetDegree(edge[0].to), b = rows.data.GetDegree(edge[1].to);
                peak = std::max(peak, (a + 1) * (b + 1));
            }
            weights.emplace_back(peak, k);
            order[k] = k;
        }
        const size_t count = std::min(past - first, 4 * threads / lanes);
        std::partial_sort(weights.begin(), weights.begin() + count, weights.end(), std::greater<>());
        // Sorted source indices are >= their respective destination,
        // so a previous swap cannot overwrite the next chosen source.
        std::sort(weights.begin(), weights.begin() + count,
                  [](auto a, auto b) { return a.second < b.second; });
        for (size_t k = 0; k < count; ++k)
            std::swap(order[first + k], order[weights[k].second]);
    }
    return order;
}

// Reset to the closest boundary after a steal. A sparse terminal snapshot
// maps a slot to its predecessor index, with slot zero reserved for none.
inline size_t restoreBoundary(Probe &worker, const Delta &delta, const ReplayLayout &layout,
                              size_t updates, size_t lane, size_t target) {
    const size_t headCount = layout.headCount;
    const size_t bands = delta.seeds.size() + 1;
    const size_t start = lane * layout.band;
    const size_t past = std::min(updates, start + layout.band);
    const bool left = target - start <= past - target;
    if (worker.arms)
        worker.sums = worker.arms->seeds[lane + !left];
    if (worker.index && !worker.index->seeds.empty()) {
        worker.counts = worker.index->seeds[lane + !left];
        if (worker.index->weight)
            worker.weighted = worker.index->weightedSeeds[lane + !left];
    }
    if (left) {
        if (!lane)
            std::fill_n(worker.head.data, headCount, Delta::none);
        else
            std::copy_n(delta.seeds[lane - 1], headCount, worker.head.data);
        return start;
    } else {
        if (delta.sparse && lane + 1 == bands)
            std::iota(worker.head.data, worker.head.data + headCount, Delta::none);
        else {
            const auto *endHeads = lane + 1 == bands ? delta.scratch.get() : delta.seeds[lane];
            std::copy_n(endHeads, headCount, worker.head.data);
        }
        return past;
    }
}

inline void seekPrefix(Probe &worker, const Delta &delta, size_t &cursor, size_t j) {
    while (cursor > j) {
        const auto *pair = delta.links.get() + 2 * --cursor;
        worker.moveCounts(cursor, -1);
        worker.head[pair[1].to] = pair[0].next;
        worker.head[pair[0].to] = pair[1].next;
    }
    while (cursor < j)
        worker.advance(cursor++);
}

// After cancellation only the contiguous claimed prefix may reach the graph.
inline void repairPrefix(Delta &delta, size_t vertices, const std::vector<InsertUnit> &stream,
                         std::span<const uint> selected, size_t applied) {
    if (applied != selected.size()) {
        // A timeout may leave holes. Reconstruct just the accepted
        // prefix. Existing links point only to earlier entries.
        std::fill_n(delta.scratch.get(), vertices, Delta::none);
        for (size_t j = 0; j < applied; ++j) {
            const auto &e = stream[selected[j]];
            delta.scratch[e.id1] = 2 * j;
            delta.scratch[e.id2] = 2 * j + 1;
        }
    }
}

} // namespace paracosm::safe_update
