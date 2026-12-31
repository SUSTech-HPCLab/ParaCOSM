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

    std::atomic<unsigned> backoff{0};

    // Both orders can explode. Compare clipped work on the same
    // insertion instead of permanently rejecting the second order on
    // its first expensive sample. Run returns work, never a match count.
    // Only a completed traversal may change the caller's tally.
    template<class Run>
    void budgeted(size_t &total, size_t cap, size_t budget, Run run) {
        constexpr auto relaxed = std::memory_order_relaxed;
        const size_t saved = total;
        int pick = choice.load(relaxed);
        if (pick < 0 && issued.load(relaxed) < pairs) {
            const uint k = issued.fetch_add(1, relaxed);
            if (k < pairs) {
                bool have = false;
                size_t answer = saved;
                for (unsigned pass = 0; pass < 2; ++pass) {
                    const unsigned side = (k ^ pass) & 1;
                    total = saved;
                    const size_t visited = run(side != 0, budget);
                    sum[side].fetch_add(std::min(visited, budget), relaxed);
                    if (visited <= budget) {
                        if (have && answer != total)
                            mismatch.store(true, relaxed);
                        have = true;
                        answer = total;
                    }
                }
                const size_t a = sum[0].load(relaxed), b = sum[1].load(relaxed);
                pick = b * 11 < a * 10;
                if (done.fetch_add(1, std::memory_order_acq_rel) + 1 == pairs)
                    choice.store(sum[1].load() * 11 < sum[0].load() * 10, relaxed);
                if (have) {
                    total = answer;
                    return;
                }
                total = saved;
                fallback.fetch_add(1, relaxed);
                run(pick, SIZE_MAX);
                return;
            }
        }
        // The last samples may still be in flight. A very costly late
        // prefix gets one bounded attempt with the opposite order.
        if (pick < 0)
            pick = sum[1].load(relaxed) < sum[0].load(relaxed);
        // After two expensive orders on the same insertion, increase
        // the next limit. Avoid repeatedly paying for three traversals
        // on inherently heavy anchors. Only clear evidence can switch.
        unsigned shift = backoff.load(relaxed);
        const size_t limit = budget << (2 + shift);
        if (run(pick, limit) <= limit)
            return;
        fallback.fetch_add(1, relaxed);
        total = saved;
        const size_t other = run(!pick, limit);
        if (other <= limit) {
            // A clear win can change the hint for later prefixes.
            if (other < limit / 8 && total != cap) {
                if (choice.compare_exchange_strong(pick, 1 - pick, relaxed))
                    backoff.store(0, relaxed);
            } else if (shift < 5) {
                backoff.compare_exchange_strong(shift, shift + 1, relaxed);
            }
            return;
        }
        if (shift < 5)
            backoff.compare_exchange_strong(shift, shift + 1, relaxed);
        total = saved;
        run(pick, SIZE_MAX);
    }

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
