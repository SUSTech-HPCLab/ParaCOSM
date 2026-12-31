// Included by probe.hpp after the complete Probe declaration.
namespace paracosm::safe_update {

inline size_t Probe::browse(Branches &job) {
    size_t taken = 0;
    // Use progressively finer claims as the exposed range drains.
    while (total < cap) {
        const size_t next = job.next.load(std::memory_order_relaxed);
        if (next >= job.candidates.size())
            break;
        const size_t left = job.candidates.size() - next;
        const size_t batch = left > 2 * job.grain * job.fanout ? job.grain : 1;
        const size_t i = job.next.fetch_add(batch, std::memory_order_relaxed);
        if (i >= job.candidates.size())
            break;
        auto part = job.candidates.subspan(i, std::min(batch, job.candidates.size() - i));
        if (job.plan[job.depth].simple)
            scan<true>(job.plan, job.depth, job.pivot, part, none);
        else
            scan(job.plan, job.depth, job.pivot, part, none);
        taken += part.size();
    }
    return taken;
}

inline bool Probe::donate(std::span<const Step> plan, size_t d, Required pivot,
            std::span<const uint> candidates, size_t spent, size_t sampled) {
    // Costs are DFS work units per visited sibling. Division keeps
    // the residual-work test bounded even on very wide frontiers.
    const size_t cost = std::max<size_t>(1, spent / sampled);
    const size_t threshold = (level ? 1024u : 4096u) * (coarse ? 16u : 1u);
    if (cost <= ((model ? 1024u : threshold) - 1) / candidates.size())
        return false;
    auto &p = *pool;
    std::unique_lock guard(p.lock, std::try_to_lock);
    if (!guard || !p.idle || p.offer)
        return false;
    Branches job{plan, d, level + 1, pivot, candidates, path, tail, head.data, home,
                 borrower ? borrowedSums : sums.data()};
    // Snapshot under the lock. Later changes in idle count affect
    // only load balance, never which candidates belong to this job.
    job.fanout = 1 + p.idle;
    job.grain = model ? model->batch(cost, candidates.size(), p.idle, level)
                      : std::clamp<size_t>(512 / cost, 1, 8);
    if (!job.grain)
        return false;
    // The owner will join all borrowers before returning. Finish
    // this traversal exactly instead of retrying shared branches.
    allowance = SIZE_MAX;
    p.offer = &job;
    p.available.store(false, std::memory_order_relaxed);
    ++p.splits;
    guard.unlock();
    p.changed.notify_all();
    // Descendants can publish as soon as the outer range drains.
    // Joining happens bottom-up, before the parent prefix is released.
    ++level;
    browse(job);
    --level;
    guard.lock();
    p.withdraw(job);
    job.joined.wait(guard, [&] { return !job.helpers; });
    if (job.stolen) {
        ++p.shared;
        p.maxLevel = std::max(p.maxLevel, job.level);
        if (level) {
            ++p.nested;
            p.relayed += borrower;
            p.nestedCandidates += job.stolen;
        }
    }
    p.stolen += job.stolen;
    total += std::min(cap - total, job.sum);
    return true;
}

// Idle probes can lend their private scratch both before the write
// gate and after committing rows. A borrower never advances the heads.
template<class Commit>
inline void Probe::retire(Domains &domains, int team, Commit commit) {
    auto &p = *pool;
    const int threshold = team - team / 8;
    domains.arrive(team, threshold);
    // Late arrivals can join the writers without first contending
    // with the entire awakened pool for its offer mutex.
    bool wrote = domains.arrived.load() >= threshold;
    if (wrote) {
        commit();
        if (domains.arrived.load() == team)
            return;
    }
    std::unique_lock guard(p.lock);
    for (;;) {
        if (!wrote && domains.arrived.load() >= threshold) {
            guard.unlock();
            commit();
            wrote = true;
            if (domains.arrived.load() == team)
                return;
            guard.lock();
        }
        if (domains.arrived.load() == team)
            return;
        if (!p.offer) {
            // Keep helpers for late splits without parking a whole
            // socket on the last owner's condition variable.
            if (wrote && !p.shared && p.idle >= 4)
                return;
            ++p.idle;
            p.available.store(true, std::memory_order_relaxed);
            p.changed.wait(guard, [&] {
                return p.offer || domains.arrived.load() >= (wrote ? team : threshold);
            });
            --p.idle;
            p.available.store(p.idle && !p.offer, std::memory_order_relaxed);
            continue;
        }
        Branches &job = *p.offer;
        ++job.helpers;
        guard.unlock();
        resetHubs();
        work = 0;
        validSlots = 0;
        path = job.path;
        head.data = job.head;
        borrowedSums = job.sums;
        tail = job.tail;
        total = 0;
        borrower = true;
        level = job.level;
        const auto taken = browse(job);
        level = 0;
        borrower = false;
        guard.lock();
        job.stolen += taken;
        if (home != job.ownerNode) {
            p.remoteCandidates += taken;
            ++p.remoteBorrows;
        }
        job.sum += std::min(cap - job.sum, total);
        if (!--job.helpers)
            job.joined.notify_one();
        p.withdraw(job);
    }
}

} // namespace paracosm::safe_update
