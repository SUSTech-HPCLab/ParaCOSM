#pragma once

#include "prepare.hpp"
#include "replay.hpp"
#include "scheduler.hpp"
#include "writeback.hpp"
#include <iomanip>

namespace paracosm::safe_update {

// Per-call result storage and OpenMP scheduling. Reads and writes may overlap.
inline double elapsedMs(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

struct alignas(64) Timing {
    double search = 0, start = 0, finish = 0;
    size_t joins = 0;
};

struct Pipeline {
    const size_t threads;
    std::vector<size_t> jobs, remoteJobs, advances, loads;
    std::vector<Timing> timing;
    using Wide = SmallBindings::Wide;
    std::unique_ptr<size_t[]> counts;
    std::unique_ptr<Wide[]> wideCounts;
    Wide count(size_t j) const { return wideCounts ? wideCounts[j] : counts[j]; }
    size_t applied = 0, writers = 0;
    double search_ms = 0, first = 0, last = 0;

    Pipeline(size_t threads, size_t updates)
        : threads(threads), jobs(threads), remoteJobs(threads), advances(threads), loads(threads),
          timing(threads), counts(new size_t[updates]) {}

    template<class Commit>
    void runAnchors(const PreparedQuery &plan, const Rows &rows, const Support &support,
             const LeafIndex &index, Delta &delta, Domains &domains, const ReplayLayout &layout,
             std::span<const uint> selected, size_t cap, std::atomic_bool &stop,
             RowWriter &writer, Clock::time_point t0, Commit commitRows) {
        const auto &stream = rows.data.updates_vec_;
        const size_t band = layout.band, grain = layout.grain;
        const size_t bands = delta.seeds.size() + 1;
        const size_t chunks = (selected.size() + grain - 1) / grain;
        PartitionQueues queues(bands, domains.ids.size(), chunks, band / grain);
        std::vector<std::atomic<uint8_t>> claimed(chunks);
        auto unclaimed = [](const auto &flag) { return flag.load(std::memory_order_relaxed) == 0; };
#pragma omp parallel num_threads(threads)
        {
            const int tid = omp_get_thread_num();
            const size_t home = domains.index(currentNode());
            Probe worker{rows, plan.plans, cap, plan.routes, delta, layout.heads + tid * layout.pitch};
            worker.home = home;
            if (plan.intersections && plan.intersections->small)
                worker.index = plan.intersections.get();
            worker.arms = plan.arms.get();
            worker.coarse = !plan.priority.empty();
            worker.model = plan.cost.handoff ? &plan.cost : nullptr;
            worker.forest = plan.forest.empty() ? nullptr : plan.forest.data();
            if (!index.copies.empty())
                worker.projected = index.copies[home].get();
            worker.pool = &domains.pools[localStealing ? home : 0];
            worker.dispatch = &plan.dispatch;
            worker.support = support.roles.get();
            worker.alternative = plan.alternatives.empty() ? nullptr : plan.alternatives.data();
            worker.trials = plan.trials.get();
            worker.tails = plan.tails.empty() ? nullptr : plan.tails.data();
            worker.alternativeTails = plan.alternativeTails.empty() ? nullptr : plan.alternativeTails.data();
            size_t cursor = 0, done = 0;
            // Neighbouring workers share a queue and its incoming heads.
            const int team = omp_get_num_threads();
            size_t lane = queues.firstLane(tid, team, home, domains, delta.nodes);
            size_t remote = 0;
            size_t current = bands;
            size_t moves = 0;
            // Adjacent worker IDs take opposite ends on compact wide teams.
            // Both directions share one ticket and stay monotone per lane.
            bool reverse = layout.bidirectional && (tid & 1);
            while (!stop) {
                size_t chunk = queues.claim(lane, reverse);
                if (chunk == chunks) {
                    const size_t r = queues.chooseVictim(home, lane);
                    if (!r)
                        break;
                    // Use the same locality-weighted estimate as the victim
                    // selection. Direction only affects work distribution.
                    // When search dominates, preserve the forward order for
                    // heavy chunks. Amortize a clock read over an entire lane.
                    reverse = r <= band / grain / 2 && elapsedMs(t0) <= 0.05 * done;
                    continue;
                }
                if (!plan.priority.empty())
                    chunk = plan.priority[chunk];
                // Irrevocable claim: cancellation is checked only between
                // chunks. Every j below must be processed, even after stop.
                // The flag conveys no counts or graph data.
                claimed[chunk].store(1, std::memory_order_relaxed);
                const size_t first = chunk * grain;
                const size_t end = std::min(first + grain, selected.size());
                const size_t target = reverse ? end - 1 : first;
                if (current != lane) {
                    current = lane;
                    ++loads[tid];
                    if (localStealing)
                        remote += queues.owner(lane) != home;
                    else if (delta.nodes.size() == size_t(team))
                        remote += delta.nodes[(lane * team + bands - 1) / bands] != domains.ids[home];
                    cursor = restoreBoundary(worker, delta, layout, selected.size(), lane, target);
                }
                // Restore the exact prefix before searching either end. The
                // two links of an insertion record both predecessor heads.
                // Only this probe mutates its copy, after all borrowers join.
                moves += cursor < target ? target - cursor : cursor - target;
                moves += end - first - 1;
                for (size_t k = 0; k < end - first; ++k) {
                    const size_t j = reverse ? end - 1 - k : first + k;
                    seekPrefix(worker, delta, cursor, j);
                    const auto &edge = stream[selected[j]];
                    counts[j] = plan.indexed ? worker.groupedSearch(edge) : worker.search(edge);
                    worker.resetHubs();
                    worker.work = 0;
                    ++done;
                }
            }

            jobs[tid] = done;
            remoteJobs[tid] = remote;
            advances[tid] = moves;
            timing[tid].search = elapsedMs(t0);
            worker.retire(domains, team, [&] {
                // Write only after 7/8 of the team has finished
                // and every chunk is claimed. Otherwise defer to prefix repair.
                if (writer.drained())
                    return;
                if (writer.started() || std::none_of(claimed.begin(), claimed.end(), unclaimed))
                    commitRows(tid);
            });
            timing[tid].joins = worker.joins;
        }

        for (auto &t : timing)
            search_ms = std::max(search_ms, t.search);
        const size_t complete = std::find_if(claimed.begin(), claimed.end(), unclaimed) - claimed.begin();
        applied = std::min(selected.size(), complete * grain);
    }

    void run(PreparedQuery &plan, const Rows &rows, const Support &support,
             const LeafIndex &index, Delta &delta, Domains &domains, const ReplayLayout &layout,
             std::span<const uint> selected, size_t cap, std::atomic_bool &stop,
             RowWriter &writer, Clock::time_point t0) {
        auto commitRows = [&](size_t tid) {
            const double start = elapsedMs(t0);
            if (writer.commit()) {
                timing[tid].start = start;
                timing[tid].finish = elapsedMs(t0);
            }
        };
        auto done = [&](int tid) { timing[tid].search = elapsedMs(t0); };
        if (plan.quotient || plan.separator)
            wideCounts.reset(new Wide[selected.size()]);
        if (plan.quotient && plan.quotient->streaming) {
            if (plan.quotient->runMessages(rows, delta, selected.size(), cap, stop, wideCounts.get(), jobs,
                                           done)) {
                applied = selected.size();
                search_ms = elapsedMs(t0);
            } else if (!stop) {
                // All intermediate rows are private. On resource rejection
                // the replay heads and the mutable graph are still pristine.
                wideCounts.reset();
                plan.quotient.reset();
                plan.intersections->build(rows, delta, selected.size(), layout.band, threads);
                runAnchors(plan, rows, support, index, delta, domains, layout, selected, cap, stop, writer, t0,
                           commitRows);
            }
        } else if (plan.quotient) {
            applied = plan.quotient->run(rows, delta, selected.size(), layout.band, cap, stop, wideCounts.get(),
                                         jobs, done);
            search_ms = elapsedMs(t0);
        } else if (plan.separator) {
            applied = plan.separator->run(rows, delta, selected.size(), cap, stop, threads, wideCounts.get(), jobs,
                                          done);
            search_ms = elapsedMs(t0);
        } else {
            runAnchors(plan, rows, support, index, delta, domains, layout, selected, cap, stop,
                       writer, t0, commitRows);
        }
        repairPrefix(delta, rows.vertices, rows.data.updates_vec_, selected, applied);
        if (!writer.started()) {
#pragma omp parallel num_threads(threads)
            { commitRows(omp_get_thread_num()); }
        }
        first = elapsedMs(t0);
        for (auto t : timing) {
            if (t.finish) {
                ++writers;
                first = std::min(first, t.start);
                last = std::max(last, t.finish);
            }
        }
    }

    void report(const PreparedQuery &plan, const Rows &rows, const Delta &delta, const Domains &domains,
                const LeafIndex &index, const ReplayLayout &layout, const Support &support,
                double init_ms, double match_ms, double commit_ms) const {
        Helpers helpers;
        for (auto &p : domains.pools) {
            helpers.splits += p.splits;
            helpers.shared += p.shared;
            helpers.stolen += p.stolen;
            helpers.remoteCandidates += p.remoteCandidates;
            helpers.remoteBorrows += p.remoteBorrows;
            helpers.nested += p.nested;
            helpers.nestedCandidates += p.nestedCandidates;
            helpers.relayed += p.relayed;
            helpers.maxLevel = std::max(helpers.maxLevel, p.maxLevel);
        }
        const auto &trials = plan.trials;
        const size_t headCount = layout.headCount;
        const size_t bands = delta.seeds.size() + 1;
        size_t alternate = 0, trained = 0, pairedSamples = 0, fallbacks = 0;
        const size_t selectors = delta.runs ? rows.runs->anchors.size() : plan.alternatives.size();
        for (size_t i = 0; i < selectors; ++i) {
            if (trials[i].mismatch.load())
                throw std::logic_error("search kernels disagree on a sampled prefix");
            alternate += trials[i].choice.load() == 1;
            trained += trials[i].choice.load() >= 0;
            if (support.roles || plan.cost.handoff || delta.runs)
                pairedSamples += trials[i].done.load();
            fallbacks += trials[i].fallback.load();
        }
        double lag = 0, sumLag = 0;
        size_t active = 0, joins = 0;
        for (size_t i = 0; i < timing.size(); ++i) {
            joins += timing[i].joins;
            if (!jobs[i])
                continue;
            ++active;
            lag = std::max(lag, search_ms - timing[i].search);
            sumLag += search_ms - timing[i].search;
        }
        const auto precision = std::cout.precision();
        std::cout << "Parallel applied=" << applied << " active="
                  << active << " mean_lag_ms=" << (active ? sumLag / active : 0)
                  << " min_jobs=" << *std::min_element(jobs.begin(), jobs.end())
                  << " max_jobs=" << *std::max_element(jobs.begin(), jobs.end())
                  << " jobs=" << std::accumulate(jobs.begin(), jobs.end(), size_t{0})
                  << " head_loads=" << std::accumulate(loads.begin(), loads.end(), size_t{0})
                  << " priority=" << !plan.priority.empty()
                  << " lag_ms=" << lag << " grain=" << layout.grain
                  << " arms=" << (plan.arms ? plan.arms->seeds.front().size() : 0)
                  << " hot_keys=" << (plan.intersections ? plan.intersections->keys.size() : 0)
                  << " weighted=" << (plan.intersections && plan.intersections->weight)
                  << " tiny_roles=" << (plan.intersections ? std::popcount(plan.intersections->small) : 0)
                  << " factored=" << !plan.forest.empty()
                  << " trained=" << trained << " paired_samples=" << pairedSamples << " fallbacks=" << fallbacks
                  << " alternate=" << alternate << " head_slots=" << headCount << " partitions=" << bands
                  << " advances=" << std::accumulate(advances.begin(), advances.end(), size_t{0})
                  << " joins=" << joins << " splits=" << helpers.splits << " shared=" << helpers.shared << " stolen=" << helpers.stolen
                  << " nested=" << helpers.nested << " nested_candidates=" << helpers.nestedCandidates
                  << " relayed=" << helpers.relayed << " max_level=" << helpers.maxLevel
                  << " remote_candidates=" << helpers.remoteCandidates << " remote_borrows=" << helpers.remoteBorrows
                  << " domains=" << domains.ids.size()
                  << " replica_bytes=" << index.copies.size() * rows.vertices * sizeof(uint)
                  << " remote_loads=" << std::accumulate(remoteJobs.begin(), remoteJobs.end(), size_t{0})
                  << " writers=" << writers << std::setprecision(10)
                  << " search=" << search_ms << " write=" << match_ms - search_ms
                  << " span_ms=" << std::max(0., last - first) << " begin_ms=" << first << " end_ms=" << last
                  << " algorithm=" << plan.kernel() << " init=" << init_ms
                  << " pipeline=" << match_ms << " tail=" << commit_ms << std::setprecision(precision) << '\n';
    }
};

} // namespace paracosm::safe_update
