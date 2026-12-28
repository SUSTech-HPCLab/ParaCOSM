#pragma once

#include "plan.hpp"
#include "matching_executor/matching.h"
#include <taskflow/taskflow.hpp>
#include <atomic>
#include <functional>
#include <chrono>

namespace paracosm::safe_update {

// Ordered OpenMP and Taskflow execution. Only the caller applies updates.
constexpr size_t window = 160; // same lookahead as BatchUpdates_OpenMP

// Classify is a pure label test for GraphFlow on an edge-insertion stream.
// A worker owns an entire byte per result. Only the caller selects the first
// unsafe entry, after joining ALL workers.
class Window {
    const std::vector<InsertUnit>& stream;
    matching& engine;
    tf::Executor* pool;
    tf::Taskflow tasks;
    size_t start = 0, length = 0;
    const size_t threads;
    std::vector<uint8_t> safe;
    void classify(size_t worker) {
        const size_t lo = length*worker/threads, hi = length*(worker+1)/threads;
        for (size_t j = lo; j < hi; ++j) {
            const auto& e = stream[start+j];
            safe[j] = engine.Classify(e.id1, e.id2, e.label);
        }
    }
public:
    size_t calls = 0, tested = 0;
    double ms = 0;
    Window(const std::vector<InsertUnit>& s, matching& m, tf::Executor* p, size_t t)
        : stream(s), engine(m), pool(p), threads(t) {
        if (pool)
            for (size_t i = 0; i < threads; ++i)
                tasks.emplace([this,i]{ classify(i); });
    }
    size_t firstUnsafe(size_t cursor, bool rescan) {
        if (rescan || cursor == start+length) {
            auto t = std::chrono::steady_clock::now();
            start = cursor;
            // GraphFlow tests immutable labels only. Classify the available
            // suffix once, without applying or searching any future edge.
            length = rescan ? std::min(window,stream.size()-start) : stream.size()-start;
            safe.resize(length);
            if (pool && pool->this_worker_id() >= 0) pool->corun(tasks);
            else if (pool) pool->run(tasks).get();
            else {
                #pragma omp parallel for num_threads(threads) schedule(static)
                for (size_t i = 0; i < threads; ++i) classify(i);
            }
            ++calls;
            tested += length;
            ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now()-t).count();
        }
        // The cached suffix is consumed in input order. Do not advance past
        // the next unsafe edge until its complete search has returned.
        while (cursor < start+length && safe[cursor-start]) ++cursor;
        return cursor;
    }
    size_t end() const { return start+length; }
};

struct Prefix { uint c,d; };

// An eight-cycle minus its newly inserted edge is a seven-hop path.
// Derive both orientations from the query, independent of its vertex IDs.
struct Route8 {
    std::array<uint,6> label{};
    bool valid = false;

    Route8(const Graph& q, uint a, uint b) {
        if (q.NumVertices()!=8) return;
        for (uint i=0; i<8; ++i) if (q.GetDegree(i)!=2) return;
        uint prev=b, at=a;
        for (size_t i=0; i<7; ++i) {
            auto& ns=q.GetNeighbors(at);
            size_t k=ns[0]==prev ? 1 : 0;
            prev=at;
            at=ns[k];
            if (i<6) {
                if (at==a || at==b) return;
                label[i]=q.GetVertexLabel(at);
            }
        }
        valid=at==b;
    }
};

struct Cycle8 {
    struct Partial { uint mid, x, y; int next; };
    static constexpr size_t buckets=1024, capacity=65536;
    std::array<int,buckets> head;
    std::unique_ptr<Partial[]> left{new Partial[capacity]};
    const Rows& rows;
    explicit Cycle8(const Rows& rows) : rows(rows) {}

    // No state survives from the previous search except the allocated space.
    // On overflow the caller retries this anchor with the regular DFS.
    bool count(const Route8& route, uint a, uint b, size_t& total) {
        head.fill(-1);
        size_t used=0;
        const auto& l=route.label;

        for (uint x: rows.neighbors(a,l[0])) {
            if (x==a || x==b) continue;
            for (uint y: rows.neighbors(x,l[1])) {
                if (y==a || y==b || y==x) continue;
                for (uint m: rows.neighbors(y,l[2])) {
                    if (m==a || m==b || m==x || m==y) continue;
                    if (used==capacity) return false;
                    auto& first=head[m%buckets];
                    left[used++]={m,x,y,first};
                    first=int(used-1);
                }
            }
        }
        if (!used) return true;
        for (uint u: rows.neighbors(b,l[5])) {
            if (u==a || u==b) continue;
            for (uint v: rows.neighbors(u,l[4])) {
                if (v==a || v==b || v==u) continue;
                for (uint w: rows.neighbors(v,l[3])) {
                    if (w==a || w==b || w==u || w==v) continue;
                    for (uint m: rows.neighbors(w,l[2])) {
                        if (m==u || m==v || m==w) continue;
                        for (int i=head[m%buckets]; i>=0; i=left[i].next) {
                            const auto& p=left[i];
                            total += (p.mid==m) & (p.x!=u) & (p.x!=v) & (p.x!=w) &
                                     (p.y!=u) & (p.y!=v) & (p.y!=w);
                        }
                    }
                }
            }
        }
        return true;
    }
};

struct Search {

    Rows rows;
    std::unique_ptr<Cycle8> cycle;
    size_t joined=0, retries=0;
    std::vector<Route8> forward, reverse;
    std::vector<Plan> plans;
    const std::vector<std::vector<uint>>& orders;
    const size_t threads, threshold;
    tf::Executor* pool;
    std::vector<tf::Taskflow> flows;
    std::vector<Prefix> work;
    std::vector<size_t> results;
    const Plan* plan = nullptr;
    Path root{};
    size_t slots = 0;
    alignas(64) std::atomic<size_t> next{0};
    size_t forks = 0, parallel_items = 0;

    Search(const Graph& data, const Graph& query, const std::vector<std::vector<uint>>& orders,
           size_t threads, tf::Executor* pool, size_t threshold, bool labelled)
        : rows(data, query, true, 1, labelled), orders(orders), threads(threads), threshold(threshold), pool(pool), results(threads) {
        for (auto& order : orders) {
            forward.emplace_back(query,order[0],order[1]);
            reverse.emplace_back(query,order[1],order[0]);
        }
        plans=makePlans(query,orders);
        if (!rows.edge_labels && rows.grouped() && !forward.empty() && forward.front().valid)
            cycle=std::make_unique<Cycle8>(rows);
        auto build = [&](size_t lo) {
            for (size_t v=lo; v<std::min(lo+512, rows.vertices); ++v) rows.refresh(v);
        };
        if (pool) {
            tf::Taskflow init;
            for (size_t v=0; v<rows.vertices; v+=512) init.emplace([&,v]{build(v);});
            pool->run(init).get();
            // Keep a reusable graph for each power-of-two team size.
            // Smaller frontiers need fewer runnable tasks, even with a fixed pool.
            for (size_t slots=1;; slots=std::min(2*slots,threads)) {
                auto& graph=flows.emplace_back();
                for (size_t i=0; i<slots; ++i) graph.emplace([this,i]{run(i);});
                if (slots==threads) break;
            }
        } else {
            #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
            for (size_t v=0; v<rows.vertices; v+=512) build(v);
        }
    }

    // General fallback for other queries, multi-label edges and oversized joins.
    template<class F>
    void expand(Path& path, size_t depth, F accept) const {
        const auto& step = (*plan)[depth];
        auto pivot = step.back.front();
        auto candidates = rows.range(path[pivot.parent], step.label);
        for (size_t i=1; i<step.back.size(); ++i) {
            auto b = step.back[i];
            auto other = rows.range(path[b.parent], step.label);
            if (other.size() < candidates.size()) { pivot=b; candidates=other; }
        }
        for (const uint& v : candidates) {
            if (rows.edgeLabel(&v) != pivot.edge || (!rows.grouped() && rows.data.vlabels_[v] != step.label)) continue;
            if (std::find(path.begin(),path.begin()+depth,v) != path.begin()+depth) continue;
            bool ok = true;
            for (auto b : step.back) {
                if (b.parent == pivot.parent) continue;
                auto list = rows.range(path[b.parent],step.label);
                auto it = std::lower_bound(list.begin(),list.end(),v);
                if (it==list.end() || *it!=v || rows.edgeLabel(&*it)!=b.edge) { ok=false; break; }
            }
            if (ok) { path[depth]=v; accept(); }
        }
    }
    size_t dfs(Path& path, size_t depth) const {
        if (depth == plan->size()) return 1;
        size_t matches=0;
        expand(path, depth, [&]{matches+=dfs(path,depth+1);});
        return matches;
    }
    size_t subtree(Path& path, Prefix p) const {
        path[2]=p.c;
        path[3]=p.d;
        return dfs(path,4);
    }
    void run(size_t slot) {
        Path path=root;
        size_t matches=subtree(path,work[slot]);
        while (work.size()>slots) {
            auto i=next.fetch_add(1,std::memory_order_relaxed);
            if (i>=work.size()) break;
            matches+=subtree(path,work[i]);
        }
        results[slot]=matches;
    }
    size_t count(uint order, const std::vector<uint>& mapping) {
        plan=&plans[order];
        root[0]=mapping[orders[order][0]];
        root[1]=mapping[orders[order][1]];
        rows.refresh(root[0]);
        rows.refresh(root[1]);
        if (cycle && forward[order].valid) {
            const auto& route=forward[order];
            for (auto l:route.label) if (l>=rows.stride-1) return 0;
            ++joined;
            uint a=root[0], b=root[1];
            auto n=rows.neighbors(a,route.label[0]).size();
            auto m=rows.neighbors(b,route.label[5]).size();
            if (!n || !m) return 0;
            size_t found=0;
            // Use the narrower first frontier on the four-hop side.
            if (n<m ? cycle->count(reverse[order],b,a,found)
                    : cycle->count(route,a,b,found)) return found;
            ++retries;
        }
        if (plan->size()<=4) return dfs(root,2);
        work.clear();
        expand(root,2,[&]{
            expand(root,3,[&]{ work.push_back({root[2],root[3]}); });
        });
        if (work.empty() || work.size() < threshold) {
            size_t matches=0;
            for (auto p : work) matches+=subtree(root,p);
            return matches;
        }
        ++forks;
        parallel_items+=work.size();
        size_t bucket=0;
        slots=1;
        while (slots < threads && std::min(2*slots,threads) <= work.size()) {
            slots=std::min(2*slots,threads);
            ++bucket;
        }
        next.store(slots,std::memory_order_relaxed);
        if (pool && pool->this_worker_id() >= 0) pool->corun(flows[bucket]);
        else if (pool) pool->run(flows[bucket]).get();
        else {
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i=0; i<slots; ++i) run(i);
        }
        return std::accumulate(results.begin(),results.begin()+slots,size_t{0});
    }
};

struct ResetLayer {
    std::function<void(uint, const std::vector<uint>&, size_t&)>& layer;
    ~ResetLayer() { layer = {}; }
};

} // namespace paracosm::safe_update
