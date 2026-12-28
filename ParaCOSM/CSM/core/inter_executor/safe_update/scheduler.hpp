#pragma once

#include "domains.hpp"

namespace paracosm::safe_update {

// Partition assignment and locality-weighted stealing. No graph state is published here.
struct alignas(64) Queue {
    // A single ticket orders claims from both ends. Each half counts
    // chunks, bounded by the paired 32-bit link offsets / grain
    // plus one unsuccessful claim per worker.
    std::atomic<uint64_t> pos{0};
    static size_t taken(uint64_t ticket) {
        return uint32_t(ticket) + size_t(ticket >> 32);
    }
};

struct PartitionQueues {
    const size_t bands, groups, chunks, perBand;
    std::vector<Queue> queues;

    PartitionQueues(size_t bands, size_t groups, size_t chunks, size_t perBand)
        : bands(bands), groups(groups), chunks(chunks), perBand(perBand), queues(bands) {}

    // Alternate the direction of full stripes so early and
    // late partitions are spread over the same set of nodes.
    size_t owner(size_t i) const {
        const size_t slot = i / groups;
        if ((slot & 1) && slot < bands / groups)
            return groups - 1 - i % groups;
        return i % groups;
    }

    size_t firstLane(int tid, int team, size_t home, const Domains &domains,
                     const std::vector<unsigned> &nodes) const {
        size_t lane = size_t(tid) * bands / team;
        // Stripe early and late partitions across nodes. Distribute the
        // workers on each node evenly among its initial queues.
        if (localStealing && groups > 1 && home < bands && nodes.size() == size_t(team)) {
            size_t rank = 0, peers = 0;
            for (int t = 0; t < team; ++t)
                if (nodes[t] == domains.ids[home]) {
                    rank += t < tid;
                    ++peers;
                }
            if (peers && rank < peers) {
                const size_t stripe = rank * (1 + (bands - home - 1) / groups) / peers;
                lane = stripe * groups + owner(stripe * groups + home);
            }
        }
        return lane;
    }

    // A failed claim advances the ticket, but cannot consume a real chunk.
    size_t claim(size_t lane, bool reverse) {
        const auto ticket = queues[lane].pos.fetch_add(reverse ? (uint64_t{1} << 32) : 1,
                                                       std::memory_order_relaxed);
        const size_t begin = lane * perBand;
        const size_t limit = std::min(chunks, begin + perBand);
        if (Queue::taken(ticket) >= limit - begin)
            return chunks;
        return reverse ? limit - 1 - (ticket >> 32) : begin + uint32_t(ticket);
    }

    size_t chooseVictim(size_t home, size_t &lane) const {
        size_t r = 0;
        // Prefer nearby work, but avoid copying a full seed
        // for a nearly drained queue when another has a long tail.
        for (size_t i = 0; i < bands; ++i) {
            const auto pos = queues[i].pos.load(std::memory_order_relaxed);
            const auto end = std::min(chunks, (i + 1) * perBand);
            const auto next = i * perBand + Queue::taken(pos);
            if (next >= end)
                continue;
            size_t score = end - next;
            if (localStealing && groups > 1 && owner(i) == home)
                score += score / 4;
            if (score > r) {
                r = score;
                lane = i;
            }
        }
        return r;
    }
};

} // namespace paracosm::safe_update
