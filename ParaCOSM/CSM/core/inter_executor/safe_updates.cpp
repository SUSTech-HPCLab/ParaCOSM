#include "core/inter_executor/inter_executor.h"
#include "matching_executor/Parallel_GraphFlow/parallel_graphflow.h"
#include "safe_update/initialize.hpp"
#include "safe_update/candidates.hpp"
#include "safe_update/neighborhood.hpp"
#include "safe_update/ordered.hpp"
#include "safe_update/pipeline.hpp"
#include "safe_update/policy.hpp"
#include <fstream>
#include <cstdlib>
#include <string_view>

namespace {
std::ofstream openTrace() {
    std::ofstream trace;
    if (const char *path = std::getenv("PCSM_SAFE_TRACE")) {
        trace.open(path);
        if (!trace)
            throw std::runtime_error("cannot open PCSM_SAFE_TRACE");
    }
    return trace;
}
} // namespace

void InterExecutor::SafeUpdates(size_t& edges, size_t& changed, size_t& positive, size_t& negative,
                                std::atomic_bool& stop, size_t threads, const std::string& mode) {
    using namespace paracosm::safe_update;
    auto* gf = dynamic_cast<Parallel_Graphflow*>(matching_instance_);
    auto* indexed = dynamic_cast<IndexedMatching*>(matching_instance_);
    auto& engine = *matching_instance_;
    const auto& stream = data_graph_.updates_vec_;
    if ((!gf && !(indexed && mode == "safe_parallel")) || !threads ||
        engine.homomorphism_ || engine.print_enumeration_results_ ||
        engine.query_.NumVertices() < 3 || engine.query_.NumVertices() > 32)
        throw std::invalid_argument("safe modes require a supported matcher, fixed vertices, edge insertions, 3-32 query vertices and positive thread count");
    if (indexed && indexed->SafeOrders().empty()) indexed->PrepareSafeQuery();
    const auto [labelled, inputTypes] = validateStream(data_graph_, mode == "safe_parallel", threads);
    if (mode == "safe_parallel") {
        auto t0 = Clock::now();
        // This hash may collide. Only disjoint sets establish that
        // every update is safe, including labels introduced by the stream.
        uint64_t queryTypes = 0;
        for (uint v = 0; v < engine.query_.NumVertices(); ++v)
            for (uint l : engine.query_.GetNeighborLabels(v))
                queryTypes |= uint64_t{1} << (l & 63);
        if (!(inputTypes & queryTypes) && !std::getenv("PCSM_SAFE_VERIFY") && !stream.empty()) {
            openTrace();
            edges = stream.size();
            std::cout << "Parallel applied=0 active=0 min_jobs=0 max_jobs=0 jobs=0 head_loads=0"
                      << " partitions=0 advances=0 splits=0 shared=0 stolen=0 nested=0 nested_candidates=0"
                      << " relayed=0 max_level=0 remote_candidates=0 remote_borrows=0 domains=0"
                      << " replica_bytes=0 remote_loads=0 writers=0 search=0 write=0 span_ms=0 begin_ms=0 end_ms=0"
                      << " algorithm=empty init=0 pipeline=0 tail=0\n";
            return;
        }
        Projection projection(data_graph_, engine.query_, labelled, threads);
        const auto &query = projection.width ? projection.pattern : engine.query_;
        EdgeRuns types(data_graph_, query, labelled);
        Rows rows(data_graph_, query, false, threads, labelled, projection.width ? &projection : nullptr,
                  types.maxWidth ? &types : nullptr);
        PreparedQuery plan(query, indexed ? indexed->SafeOrders() : gf->order_vs_, rows, types);
        const char* setting = std::getenv("PCSM_SAFE_DCS");
        const std::string_view columns = setting ? setting : (indexed && indexed->neighborhood() ? "cost" : "byte");
        const bool modeled = columns == "cost";
        const bool adaptive = modeled || columns == "auto";
        if (modeled && plan.indexed && rows.masks && !rows.runs)
            plan.prepareAlternatives(query, rows);
        auto selected = selectUpdates(data_graph_, data_graph_.neighbors_, engine, rows, types,
                                      projection.width != 0, threads);
        const bool compact = plan.indexed && !projection.width && rows.vertices <= (1u << 21);
        Delta delta(rows.vertices, selected.size());
        Support support;
        // Amortize a four-byte domain per vertex on long enough streams.
        // Keep the extra array within 8 MiB and reuse existing row passes.
        if (!indexed && compact && !rows.masks && query.NumVertices() >= 8 && selected.size() >= 8192)
            support.prepare(query, rows.vertices);
        rows.summary = support.roles.get();
        LeafIndex index;
        if (plan.indexed && !rows.masks && selected.size() >= 16384)
            index.prepare(plan.plans, rows);
        if (rows.runs && types.vl == 1) {
            delta.runs.reset(new Delta::Run[2 * selected.size()]);
            for (const auto &order : plan.orders)
                types.anchors.emplace_back(order[0], order[1]);
        }
        delta.build(stream, rows.labels, threads, selected, rows, data_graph_.neighbors_, index);

        const Policy policy = adaptive ? Policy(query, rows, plan, projection.width, delta, selected.size())
                                       : Policy{};
        if (policy.ring)
            plan.prepareRings(query, rows);
        if (policy.factored)
            for (const auto &order : plan.orders)
                plan.forest.emplace_back(query, rows, order);
        // Allocate heads after Delta::build has removed duplicate insertions.
        ReplayLayout layout(delta, rows.vertices, selected.size(), threads, compact, policy.skew);
        Domains domains(delta.nodes);
        initializeRows(rows, delta, types, support, index, domains, layout, threads,
                       [&](uint v, size_t n) { data_graph_.ReserveNeighbors(v, n); },
                       [&](uint v) {
#if defined(__GNUC__) || defined(__clang__)
                           __builtin_prefetch(data_graph_.neighbors_[v].data());
                           __builtin_prefetch(data_graph_.elabels_[v].data());
#endif
                       });
        const auto auxiliary = Clock::now();
        if (modeled)
            plan.cost = SearchCost(query, rows, delta, plan.plans, selected.size(), threads,
                                   policy.factored, policy.skew);
        if (modeled ? plan.cost.priority : policy.skew && !policy.factored)
            plan.priority = prioritize(rows, delta, layout, selected.size(), threads);
        // Short trees seldom amortize the extra two-hop row pass.
        if (projection.width && (!plan.forest.empty() || policy.deep) && query.NumVertices() >= 8 &&
            selected.size() >= 8192 && selected.size() <= 262144) {
            plan.arms = std::make_unique<Arms>();
            plan.arms->compile(plan.forest);
            const bool primary = policy.deep && plan.arms->compile(plan.plans);
            const bool other = policy.deep && plan.arms->compile(plan.alternatives);
            if (!plan.forest.empty() || primary || other)
                plan.arms->build(rows, delta, selected.size(), layout.band, threads);
            if (plan.arms->seeds.empty())
                plan.arms.reset();
        }
        double auxMs = elapsedMs(auxiliary);
        if (indexed && !selected.empty()) {
            const auto start = Clock::now();
            if (!adaptive && columns != "byte" && columns != "bits")
                throw std::invalid_argument("PCSM_SAFE_DCS expects byte, bits, auto or cost");
            const bool build = modeled ? plan.cost.columns && plan.routes.empty() : policy.columns;
            const auto strategy = adaptive ? (build ? "bits" : "skip") : columns;
            if (strategy != "skip" && indexed->neighborhood()) {
                Neighborhood filter(query, rows);
                support.roles = filter.build(rows, delta, threads,
                                             indexed->shape == IndexedMatching::Shape::Local, strategy == "bits");
            } else if (strategy != "skip") {
                CandidateDAG dag(query, rows, indexed->shape);
                support.roles = strategy == "bits" ? dag.buildPacked(rows, delta, query, threads)
                                                    : dag.build(rows, delta, query, threads);
            }
            std::cout << "Index shape=" << indexed->shapeName()
                      << " columns=" << columns << " strategy=" << strategy << " dcs_ms=" << elapsedMs(start) << '\n';
        }
        if (delta.runs) {
            refine(rows, delta, types, threads, support.roles.get());
            types.compile(plan.orders, inputTypes);
            if (adaptive && !selected.empty()) {
                const auto start = Clock::now();
                plan.prepareTyped(rows, delta, selected.size(), layout.band, threads, modeled);
                auxMs += elapsedMs(start);
            }
            plan.trials.reset(new Trial[plan.orders.size()]);
        }
        uint64_t projectedVisits = 0;
        if (modeled && projection.width && !rows.runs && !rows.edge_labels && !policy.factored &&
            query.NumVertices() <= Quotient::limit && query.NumEdges() + 1 == query.NumVertices() &&
            selected.size() >= 8192 && rows.vertices <= (1u << 23) && Quotient::projectable(query)) {
            const auto start = Clock::now();
            projectedVisits = plan.projectedWork(rows, delta, support.roles.get(), selected.size(), threads);
            // Amortize the candidate scan and private state restore.
            // A cache line contains sixteen 32-bit candidate ids.
            if (projectedVisits >= 16 * rows.vertices) {
                auto candidate = std::make_unique<Quotient>();
                candidate->projection = std::make_unique<Quotient::LabelPairs>(
                    rows, query, support.roles.get(), threads);
                if (candidate->prepare(Intersections{}, {rows, candidate->projection.get()}, delta,
                                       selected.size(), threads, projectedVisits))
                    plan.quotient = std::move(candidate);
            }
            auxMs += elapsedMs(start);
        }
        if (modeled)
            std::cout << "Index visits=" << plan.cost.visits << " peak=" << plan.cost.peak
                      << " build=" << plan.cost.build << " avoid=" << plan.cost.avoid
                      << " dense=" << plan.cost.dense << " bindings="
                      << (plan.separator ? plan.separator->bindings.size() :
                          plan.quotient ? plan.quotient->bindings.size() : 0)
                      << " terms=" << (plan.quotient ? plan.quotient->terms.size() : 0)
                      << " merged_terms=" << (plan.quotient ? plan.quotient->merged : 0)
                      << " rerooted=" << (plan.quotient ? plan.quotient->rerooted : 0)
                      << " lifted=" << (plan.quotient ? plan.quotient->lifted : 0)
                      << " block_ms=" << (plan.quotient ? plan.quotient->blockMs : 0)
                      << " support_ms=" << (plan.quotient ? plan.quotient->supportMs : 0)
                      << " fill_bytes=" << (plan.quotient ? plan.quotient->workspace : 0)
                      << " bridges=" << (plan.quotient ? plan.quotient->bridges : 0)
                      << " triple_cores=" << (plan.quotient ? plan.quotient->projected : 0)
                      << " reused_factors=" << (plan.quotient ? plan.quotient->reusedFactors : 0)
                      << " static_blocks=" << (plan.quotient ? plan.quotient->blocks : 0)
                      << " eliminated=" << (plan.quotient ? plan.quotient->eliminated : 0)
                      << " fill_pairs=" << (plan.quotient ? plan.quotient->fillPairs : 0)
                      << " projected_visits=" << projectedVisits
                      << " label_pairs=" << (plan.quotient && plan.quotient->projection)
                      << " cycles=" << (plan.quotient ? plan.quotient->cycles : 0)
                      << " folded=" << (plan.quotient ? plan.quotient->folded : 0)
                      << " open_paths=" << (plan.quotient ? plan.quotient->open : 0)
                      << " sparse_cores=" << (plan.quotient ? plan.quotient->sparse : 0)
                      << " reused_cores=" << (plan.quotient ? plan.quotient->shared : 0)
                      << " cached_endpoints=" << (plan.quotient ? plan.quotient->cached : 0)
                      << " slices=" << (plan.quotient ? plan.quotient->partitions :
                                        plan.separator ? plan.separator->parts : 0)
                      << " handoff=" << plan.cost.handoff << '\n';
        auto trace = openTrace();
        Pipeline pipeline(threads, selected.size());
        const double init_ms = elapsedMs(t0);
        t0 = Clock::now();
        RowWriter writer{data_graph_.neighbors_, data_graph_.elabels_, rows, delta};
        pipeline.run(plan, rows, support, index, delta, domains, layout, selected,
                     engine.max_num_results_, stop, writer, t0);
        const auto applied = pipeline.applied;
        // Preserve the additive pipeline metric. span_ms measures the
        // complete writer interval, including overlap with search.
        double match_ms = elapsedMs(t0);
        t0 = Clock::now();
        data_graph_.edge_count_ += applied;
        uint labels = data_graph_.elabel_count_;
        if (applied && !rows.edge_labels)
            labels = std::max(labels, 1u);
        using Wide = SmallBindings::Wide;
        Wide sum = engine.PositiveResultsWide();
        size_t changes = 0, atCap = 0, wideUpdates = 0;
        for (size_t j = 0; j < applied; ++j) {
            const size_t i = selected[j];
            if (rows.edge_labels)
                labels = std::max(labels, stream[i].label + 1);
            const Wide value = pipeline.count(j);
            if (__builtin_add_overflow(sum, value, &sum))
                throw std::overflow_error("Safe Update count exceeds 128 bits");
            atCap +=
                value == engine.max_num_results_ && (!pipeline.wideCounts || engine.max_num_results_ != SIZE_MAX);
            wideUpdates += value > SIZE_MAX;
            changes += value != 0;
            if (trace.is_open())
                trace << i << ' ' << matching::FormatCount(sum) << ' ' << engine.num_negative_results_ << '\n';
        }
        if (applied) {
            data_graph_.elabel_count_ = labels;
            engine.num_positive_results_ = positive = std::min<Wide>(sum, SIZE_MAX);
            engine.safe_positive_excess_ = sum - positive;
            negative = engine.num_negative_results_;
            changed += changes;
            edges = selected[applied - 1] + 1;
        }
        double commit_ms = elapsedMs(t0);
        // The validation run also checks the committed graph. Prefix counts
        // alone would not reveal a wrong physical insertion position.
        if (std::getenv("PCSM_SAFE_VERIFY"))
            verifyGraph(data_graph_, rows, delta);
        if (applied == selected.size())
            edges = stream.size();
        std::cout << "Accounting wraps=0 at_cap=" << atCap << " wide_updates=" << wideUpdates << " aux_ms=" << auxMs
                  << " ring=" << policy.ring << " deep=" << policy.deep << '\n';
        pipeline.report(plan, rows, delta, domains, index, layout, support, init_ms, match_ms, commit_ms);
        return;
    }

    const bool tf_mode = mode.starts_with("safe_tf");
    const bool rescan = mode.ends_with("_rescan");
    std::unique_ptr<tf::Executor> pool;
    if (tf_mode) pool = std::make_unique<tf::Executor>(threads);
    Window flags(stream, *gf, pool.get(), threads);
    std::unique_ptr<Search> search;
    if (!mode.ends_with("_outer")) {
        const char* setting = std::getenv("PCSM_SAFE_THRESHOLD");
        const size_t threshold = setting ? std::stoul(setting) : 8;
        search = std::make_unique<Search>(data_graph_,gf->query_,gf->order_vs_,threads,pool.get(),threshold,labelled);
        gf->safe_layer_ = [&](uint order, const std::vector<uint>& mapping, size_t& result) {
            result += std::min(gf->max_num_results_-result, search->count(order,mapping));
        };
    }
    ResetLayer reset{gf->safe_layer_};
    auto trace = openTrace();
    size_t applied = 0;
    auto process = [&] {
        for (size_t cursor = 0; cursor < stream.size() && !stop;) {
            size_t i = flags.firstUnsafe(cursor, rescan);
            edges += i-cursor;
            cursor = i;
            if (i == flags.end()) continue;
            const auto& e = stream[i];
            ApplyUnsafeUpdate(e);
            ++applied;
            ++cursor;
            ++edges;
            size_t pos, neg;
            gf->GetNumPositiveResults(pos);
            gf->GetNumNegativeResults(neg);
            changed += pos != positive || neg != negative;
            positive = pos;
            negative = neg;
            if (trace.is_open()) trace << i << ' ' << pos << ' ' << neg << '\n';
        }
    };
    // For repeated dispatches, corun keeps the update loop on a worker.
    // For short cycle joins the caller owns the current graph and can
    // process it directly after the single parallel classification.
    if (pool && search && (!search->cycle || rescan)) {
        tf::Taskflow driver;
        driver.emplace(process);
        pool->run(driver).get();
    } else process();
    if (search) std::cout << "Search forks=" << search->forks
                          << " items=" << search->parallel_items
                          << " cycles=" << search->joined << " retries=" << search->retries << '\n';
    std::cout << "Safe windows=" << flags.calls << " tested=" << flags.tested
              << " applied=" << applied << " classify_ms=" << flags.ms << '\n';
}
