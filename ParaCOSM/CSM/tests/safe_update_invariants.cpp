// Deterministic boundary tests for the private Safe Update components.
// Keep checks active in Release builds, including builds with NDEBUG.
#include "core/inter_executor/safe_update/replay.hpp"
#include "core/inter_executor/safe_update/quotient.hpp"
#include "core/inter_executor/safe_update/scheduler.hpp"
#include "core/inter_executor/safe_update/writeback.hpp"

namespace {
using namespace paracosm::safe_update;

void require(bool ok, const char *message) {
    if (!ok)
        throw std::logic_error(message);
}

void testCost() {
    // One slice costs 100 units to restore and 100 to reduce. At
    // 2400 replay units the fourth slice saves exactly 200. More
    // concurrent bindings should leave less headroom for splitting.
    Quotient::Estimate forest{100, 2400};
    require(forest.slices(8, 200, 1) == 4, "wrong marginal split boundary");
    require(forest.slices(8, 200, 8) == 3, "independent jobs not charged");
    require(forest.slices(2, 200, 1) == 2, "exceeded available snapshots");
    forest.restore = 2000;
    require(forest.slices(8, 200, 1) == 1, "unprofitable forest split");

    SearchCost model;
    model.handoff = 4096;
    require(!model.batch(64, 128, 0, 0), "no helpers");
    require(!model.batch(64, 0, 4, 0), "empty suffix");
    require(!model.batch(0, 128, 4, 0), "no measured work");
    require(!model.batch(32, 128, 4, 0), "unprofitable root split");
    require(model.batch(32, 128, 4, 1) > 0, "profitable nested split");
    require(model.batch(SIZE_MAX, 128, 4, 0) == 1, "cost overflow");
    require(model.batch(64, 128, 4, 0) < model.batch(64, 128, 1, 0),
            "more helpers should receive smaller batches");
    JoinWindow::Domain d;
    d.clear();
    for (uint i = 0; i < 64; ++i) {
        d.add(i * 1234567);
        d.add(i * 1234567);
    }
    require(d.n == 64 && !d.lookup(17), "window membership");
    for (uint i = 0; i < 64; ++i)
        require(d.lookup(i * 1234567) == (uint64_t{1} << i), "wrong mask position");
}

void testClaims() {
    // Exhaust all forward/backward claim sequences on one full band and
    // a partial final band. A failed claim must never reopen a chunk.
    for (unsigned mask = 0; mask < 128; ++mask) {
        PartitionQueues queues(2, 2, 7, 4);
        unsigned seen = 0;
        for (unsigned j = 0; j < 7; ++j) {
            const auto lane = j < 4 ? 0u : 1u;
            const auto chunk = queues.claim(lane, (mask >> j) & 1);
            require(chunk < 7 && chunk / 4 == lane, "claim outside band");
            seen |= 1u << chunk;
        }
        require(seen == 127, "duplicate or missed chunk");
        size_t victim = 0;
        require(queues.claim(0, true) == 7 && queues.claim(1, false) == 7 &&
                !queues.chooseVictim(0, victim), "exhausted queue returned work");
    }
}

void testTrials() {
    for (unsigned first = 0; first < 2; ++first) {
        Trial trial;
        trial.issued = first;
        size_t total = 7;
        unsigned calls = 0;
        trial.paired(total, 100, [&](bool alternate, bool) {
            require(total == 7, "retry inherited speculative matches");
            total += alternate ? 30 : 5;
            ++calls;
            return !alternate;
        });
        require(total == 12 && calls == 2 && trial.done == 0 &&
                trial.fallback == 1 && trial.choice == 0, "failed pair counted twice");
    }
    Trial trial;
    size_t total = 0;
    trial.paired(total, 10, [&](bool alternate, bool) {
        total += alternate ? 2 : 1;
        return true;
    });
    require(trial.mismatch, "disagreeing kernels went undetected");

    // A previously selected order can encounter a much wider suffix.
    // Its incomplete tally must not leak into the retry or the next call.
    Trial selected;
    selected.choice = 1;
    total = 13;
    for (int repeat = 0; repeat < 2; ++repeat) {
        const size_t saved = total;
        selected.paired(total, 100, [&](bool other, bool warmup) {
            require(!warmup && total == saved, "late retry lost the saved tally");
            total += other ? 25 : 7;
            return !other;
        });
        require(total == saved + 7 && selected.fallback == 1 && selected.choice == 0,
                "late retry did not disable the over-budget order");
    }

    // Cover both sample orders, one or both orders running out of
    // budget, and a successful result exactly at the count cap.
    for (unsigned first : {0u, 1u})
        for (unsigned rejected = 0; rejected < 4; ++rejected)
            for (size_t limit : {18u, 100u}) {
                Trial t;
                t.issued = first;
                total = 11;
                unsigned calls = 0;
                t.budgeted(total, limit, 128, [&](bool side, size_t budget) -> size_t {
                    require(total == 11, "failed trial polluted retry");
                    ++calls;
                    if (budget != SIZE_MAX && (rejected & (1u << side))) {
                        total = limit;
                        return budget + 1;
                    }
                    total += 7;
                    return 42;
                });
                require(total == 18 && !t.mismatch && calls == 2 + (rejected == 3),
                        "paired trial did not count exactly once");
            }
    Trial adaptive;
    total = 0;
    for (uint i = 0; i < Trial::pairs; ++i)
        adaptive.budgeted(total, 500, 64, [&](bool side, size_t) {
            ++total;
            return side ? 4u : 16u;
        });
    require(adaptive.choice == 1 && total == Trial::pairs, "wrong work winner");
    adaptive.budgeted(total, 500, 64, [&](bool side, size_t budget) {
        require(total == Trial::pairs, "late retry inherited speculative tally");
        total += side ? 60 : 4;
        return side ? budget + 1 : size_t{3};
    });
    require(total == Trial::pairs + 4 && adaptive.choice == 0 && adaptive.fallback == 1,
            "late budget did not reverse decision");
    adaptive.budgeted(total, 500, 64, [&](bool, size_t budget) {
        total += budget == SIZE_MAX ? 1 : 9;
        return budget == SIZE_MAX ? size_t{2000} : budget + 1;
    });
    require(total == Trial::pairs + 5 && adaptive.fallback == 2, "failed exact retry");
    Trial disagree;
    disagree.budgeted(total, 500, 64, [&](bool side, size_t) {
        total += side ? 1 : 2;
        return 6u;
    });
    require(disagree.mismatch, "paired work disagreement went undetected");

    Trial alternating;
    unsigned visits[2]{};
    for (unsigned j = 0; j < Trial::samples; ++j)
        alternating.alternating([&](bool alternate) { ++visits[alternate]; });
    require(visits[0] == visits[1] && alternating.done == Trial::samples &&
            alternating.choice >= 0, "incomplete alternating trial");
}

void testPrefix() {
    std::vector<InsertUnit> stream{{'e', true, 0, 1, 0}, {'e', true, 1, 2, 0},
                                   {'e', true, 0, 3, 0}, {'e', true, 3, 2, 0}};
    const std::array<uint, 3> selected{0, 2, 3};
    Delta delta(4, selected.size());
    // The final insertion was claimed out of order. The safe prefix ends
    // after two selected positions, which are not consecutive input lines.
    repairPrefix(delta, 4, stream, selected, 2);
    const std::array<uint, 4> expected{2, 1, Delta::none, 3};
    require(std::equal(expected.begin(), expected.end(), delta.scratch.get()), "bad prefix heads");
    repairPrefix(delta, 4, stream, selected, 0);
    require(std::all_of(delta.scratch.get(), delta.scratch.get() + 4,
                        [](uint p) { return p == Delta::none; }), "empty prefix retained edges");
}

void testWriteback() {
    // More than eight pending edges exercises both insertion and backward merge.
    std::vector<uint> neighbors{0, 6, 15}, labels{10, 16, 25};
    std::vector<Delta::Link> links;
    uint head = Delta::none;
    for (uint id : {11, 4, 2, 12, 5, 1, 10, 14, 13, 8, 3, 7, 9}) {
        links.push_back({id, id + 10, head, 0});
        head = links.size() - 1;
    }
    PendingEdges pending;
    mergeRow(neighbors, labels, true, links.data(), head, pending);
    require(neighbors.size() == 16 && labels.size() == 16, "lost neighbors");
    for (uint v = 0; v < 16; ++v)
        require(neighbors[v] == v && labels[v] == v + 10, "misaligned edge label");
}
} // namespace

int main() {
    testCost();
    testClaims();
    testTrials();
    testPrefix();
    testWriteback();
}
