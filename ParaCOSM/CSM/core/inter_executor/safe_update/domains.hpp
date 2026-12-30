#pragma once

#include "plan.hpp"
#include <atomic>
#include <condition_variable>
#include <mutex>
#ifdef __linux__
#include <sys/syscall.h>
#include <unistd.h>
#endif

namespace paracosm::safe_update {

// NUMA placement and lifetime of borrowed search ranges.
// Sample once per parallel region. Without a binding policy or OS support,
// keep one shared pool. Node placement never affects update visibility.
constexpr bool localStealing = true;
inline unsigned currentNode() {
#if defined(__linux__) && defined(SYS_getcpu)
    unsigned node;
    if (omp_get_proc_bind() != omp_proc_bind_false &&
        syscall(SYS_getcpu, nullptr, &node, nullptr) == 0)
        return node;
#endif
    return 0;
}

// Share only work from a single frozen update. All participants finish
// before its owner advances the incoming heads or applies a leaf factor.
struct Branches {
    std::span<const Step> plan;
    size_t depth;
    unsigned level;
    Required pivot;
    std::span<const uint> candidates;
    Path path;
    const Tail *tail;
    uint *head;
    size_t ownerNode;
    const uint64_t *sums;
    alignas(64) std::atomic<size_t> next{0};
    size_t helpers = 0, sum = 0, stolen = 0;
    size_t grain = 1, fanout = 1;
    std::condition_variable joined{};
};

struct alignas(64) Helpers {
    std::mutex lock;
    std::condition_variable changed;
    Branches *offer = nullptr;
    int idle = 0;
    size_t remoteCandidates = 0, remoteBorrows = 0;
    std::atomic<bool> available{false};
    size_t splits = 0, stolen = 0, shared = 0;
    size_t nested = 0, nestedCandidates = 0, relayed = 0;
    unsigned maxLevel = 0;

    // Called under lock. Once the range has been drained another owner
    // can publish, even while the last branches are still being searched.
    void withdraw(Branches &job) {
        if (offer == &job) {
            offer = nullptr;
            available.store(idle > 0, std::memory_order_relaxed);
        }
    }
};

// A borrowed subtree refers to the owner's private head array. Keep that
// handoff local. Whole chunks can still migrate after local queues drain.
struct Domains {
    std::vector<unsigned> ids;
    std::vector<Helpers> pools;
    alignas(64) std::atomic<int> arrived{0};

    explicit Domains(std::vector<unsigned> nodes)
        : ids(uniqueNodes(std::move(nodes))), pools(ids.size()) {}
    static std::vector<unsigned> uniqueNodes(std::vector<unsigned> ids) {
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        return ids;
    }
    size_t index(unsigned node) const {
        auto it = std::find(ids.begin(), ids.end(), node);
        return it == ids.end() ? 0 : it - ids.begin();
    }
    void arrive(int team, int threshold) {
        // Only the write threshold and final arrival require global wakes.
        // Acquire each wait mutex separately to avoid missing either signal.
        const int n = 1 + arrived.fetch_add(1);
        if (n == threshold || n == team)
            for (auto &p : pools) {
                {
                    std::lock_guard guard(p.lock);
                    if (!p.idle)
                        continue;
                }
                p.changed.notify_all();
            }
    }
};

} // namespace paracosm::safe_update
