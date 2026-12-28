#pragma once

#include "utils/types.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>

namespace paracosm::safe_update {

// One selector per anchor. Keep the two sampling policies together.
using Clock = std::chrono::steady_clock;

// The same query can benefit from different orders at different anchors.
// Each sample is a real search on a previously unclaimed update. Only
// the scheduling hint is shared. Counters never publish graph data.
struct alignas(64) Trial {
    std::atomic<uint> issued{0}, done{0};
    std::atomic<uint64_t> sum[2]{};
    std::atomic<int> choice{-1};
    // Alternate 64 observations per order. Square-root time limits
    // the influence of one preemption, and close calls retain the
    // original order. A slow observer cannot block another worker.
    static constexpr unsigned samples = 128;

    template<class Run>
    void alternating(Run run) {
        const int selected = choice.load(std::memory_order_relaxed);
        if (selected >= 0)
            return run(selected != 0);
        const auto k = issued.fetch_add(1, std::memory_order_relaxed);
        if (k >= samples)
            return run(false);
        const auto begin = Clock::now();
        run(k % 2 != 0);
        const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - begin).count();
        sum[k % 2].fetch_add(std::sqrt(std::max<int64_t>(ns, 0)), std::memory_order_relaxed);
        if (done.fetch_add(1, std::memory_order_acq_rel) + 1 == samples)
            choice.store(sum[1].load() * 21 < sum[0].load() * 20, std::memory_order_relaxed);
    }

    // For paired trials we compare both kernels on exactly the
    // same prefix. A pair has one owner, and only one count is credited.
    static constexpr unsigned pairs = 64;
    std::atomic<bool> mismatch{false};
    std::atomic<uint> fallback{0};

    template<class Run>
    void paired(size_t &total, size_t cap, Run run) {
        constexpr auto relaxed = std::memory_order_relaxed;
        const auto saved = total;
        auto useChosen = [&](bool second) {
            if (!run(second, false)) {
                // A data-dependent fanout exceeded the speculative budget.
                // All path and tally state is private. Replay heads are unchanged.
                total = saved;
                choice.store(0, relaxed);
                fallback.fetch_add(1, relaxed);
                run(false, false);
            }
        };
        int pick = choice.load(relaxed);
        if (pick >= 0)
            return useChosen(pick != 0);
        // Do not keep issuing tickets behind a slow training observation.
        if (issued.load(relaxed) >= pairs)
            return useChosen(false);
        const uint k = issued.fetch_add(1, relaxed);
        if (k >= pairs)
            return useChosen(false);
        size_t first = 0;
        for (uint pass = 0; pass < 2; ++pass) {
            // Alternate the first kernel to balance cold-row effects.
            const uint side = (k ^ pass) & 1;
            total = saved;
            const auto begin = Clock::now();
            const bool finished = run(side != 0, true);
            const auto elapsed = Clock::now() - begin;
            if (!finished) {
                choice.store(0, relaxed);
                fallback.fetch_add(1, relaxed);
                if (pass)
                    total = first;
                else {
                    total = saved;
                    run(false, false);
                }
                return;
            }
            if (!pass)
                first = total;
            else if (first != total)
                mismatch.store(true, relaxed);
            if (total == cap) {
                // A truncated tree is not representative of the full cost.
                choice.store(0, relaxed);
                return;
            }
            const auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
            const auto cost = std::sqrt(std::clamp<int64_t>(ns, 0, 1000000));
            sum[side].fetch_add(static_cast<uint64_t>(cost), relaxed);
        }
        // Only complete pairs vote. A truncated pair pins the default
        // and keeps this counter below the publication threshold.
        if (done.fetch_add(1, std::memory_order_acq_rel) + 1 == pairs)
            choice.store(sum[1].load(relaxed) * 11 < sum[0].load(relaxed) * 10, relaxed);
    }
};

} // namespace paracosm::safe_update
