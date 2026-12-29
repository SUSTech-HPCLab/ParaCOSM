#include <chrono>
#include <memory>
#include <set>
#include <iostream>
#include <numeric>
#include <string>
#include <thread>
#include <filesystem>
#include <algorithm>
#include <unistd.h>
#include <sys/wait.h>

#include <omp.h>

#include "utils/CLI11.hpp"
#include "utils/globals.h"
#include "utils/types.h"

#include "graph_storage/graph.h"
#include "matching_executor/matching.h"


#include "matching_executor/SJTree/sj_tree.h"
#include "matching_executor/TurboFlux/turboflux.h"
#include "matching_executor/GraphFlow/graphflow.h"
#include "matching_executor/SymBi/symbi.h"
#include "matching_executor/Iedyn/iedyn.h"

#include "matching_executor/Parallel_SymBi/parallel_symbi.h"
#include "matching_executor/Parallel_TurboFlux/parallel_turboflux.h"
#include "matching_executor/Parallel_GraphFlow/parallel_graphflow.h"
#include "matching_executor/Parallel_CaLiG/parallel_calig_class.h"
#include "matching_executor/Parallel_NewSP/newsp_adapter.h"

#include "core/inter_executor/inter_executor.h"

#define Print_Time_Nano_Main(str, start) std::cout << str << std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count() / 1e6 << " ms" << std::endl
#define Print_Time_Milli_Main(str, start) std::cout << str << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - start).count() << " ms" << std::endl





// // Legacy function wrapper for backward compatibility
// // This maintains the exact same interface as the original BatchUpdates3 function
// inline void BatchUpdates3_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates, 
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last, 
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {
    
//     InterExecutor executor(data_graph, mm);
//     executor.BatchUpdates3(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// // Wrapper for InterExecutor::BatchUpdates (port of free BatchUpdates)
// inline void BatchUpdates_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {

//     InterExecutor executor(data_graph, mm);
//     executor.BatchUpdates(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// // Wrapper for InterExecutor::BatchUpdates2 (port of free BatchUpdates2)
// inline void BatchUpdates2_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {

//     InterExecutor executor(data_graph, mm);
//     executor.BatchUpdates2(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// // Wrapper for InterExecutor::BatchUpdates_OpenMP (port of free BatchUpdates_OpenMP)
// inline void BatchUpdates_OpenMP_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {

//     InterExecutor executor(data_graph, mm);
//     executor.BatchUpdates_OpenMP(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// // Wrapper for InterExecutor::ProcessBatchUpdatesQueue (port of free ProcessBatchUpdates)
// inline void ProcessBatchUpdates_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {

//     InterExecutor executor(data_graph, mm);
//     executor.ProcessBatchUpdatesQueue(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// // Wrapper for InterExecutor::SingleThreadUpdate (port of free SingleThreadUpdate)
// inline void SingleThreadUpdate_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
//     size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
//     size_t& negative_num_results_last, std::atomic_bool& reach_time_limit) {

//     InterExecutor executor(data_graph, mm);
//     executor.SingleThreadUpdate(
//         num_v_updates, num_e_updates, unsafe_updates, count,
//         positive_num_results_last, negative_num_results_last,
//         reach_time_limit
//     );
// }

// Unified wrapper: dispatch by update_mode string and call the corresponding InterExecutor method
inline void RunUpdates_InterExecutor(Graph& data_graph, matching* mm, size_t& num_v_updates, size_t& num_e_updates,
    size_t& unsafe_updates, size_t& count, size_t& positive_num_results_last,
    size_t& negative_num_results_last, std::atomic_bool& reach_time_limit, const std::string& update_mode,
    size_t num_threads = 8) {

    InterExecutor executor(data_graph, mm);

    if (update_mode == "taskflow") {
        executor.BatchUpdates_Taskflow(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "safe_parallel" || update_mode == "safe_tf" || update_mode == "safe_omp" ||
        update_mode == "safe_tf_outer" || update_mode == "safe_omp_outer" ||
        update_mode == "safe_tf_rescan" || update_mode == "safe_omp_rescan") {
        executor.SafeUpdates(num_e_updates, unsafe_updates, positive_num_results_last,
                             negative_num_results_last, reach_time_limit, num_threads, update_mode);
    } else if (update_mode == "batch") {
        executor.BatchUpdates(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "batch2") {
        executor.BatchUpdates2(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "batch3") {
        executor.BatchUpdates3(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "batch4") {
        executor.BatchUpdates4(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "openmp") {
        executor.BatchUpdates_OpenMP(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "queue") {
        executor.ProcessBatchUpdatesQueue(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "single") {
        executor.SingleThreadUpdate(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "persistent") {
        executor.BatchUpdates_Persistent(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit, num_threads);
    } else if (update_mode == "batch_all") {
        executor.BatchUpdates_AllAtOnce(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit, num_threads);
    } else if (update_mode == "versioned") {
        executor.BatchUpdates_Versioned(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit, num_threads);
#ifndef PCSM_CPU_ONLY
    } else if (update_mode == "gpu") {
        executor.BatchUpdates_GPU(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "gpu_all") {
        executor.BatchUpdates_GPU_AllAtOnce(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "gpu_bfs") {
        executor.BatchUpdates_GPU_BFS(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "gpu_bfs_single") {
        executor.BatchUpdates_GPU_BFS_Single(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
    } else if (update_mode == "gpu_bfs_versioned") {
        executor.BatchUpdates_GPU_BFS_Versioned(
            num_v_updates, num_e_updates, unsafe_updates, count,
            positive_num_results_last, negative_num_results_last, reach_time_limit);
#endif
    } else {
        throw std::invalid_argument("unknown update mode: " + update_mode);
    }
}


// ---------------------------------------------------------------------------
// Use the same factory for individual queries and forked directory workers.
static std::unique_ptr<matching> make_matcher(
    const std::string& algorithm, Graph& query_graph, Graph& data_graph,
    uint max_num_results, bool print_prep, bool print_enum, bool homo,
    size_t thread_num, size_t auto_tuning, const std::vector<std::vector<uint>>& orders)
{
    // Single Thread Version
    if (algorithm == "sj-tree")
        return std::make_unique<SJTree>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo);
    else if (algorithm == "graphflow")
        return std::make_unique<Graphflow>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo);
    else if (algorithm == "turboflux")
        return std::make_unique<TurboFlux>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo);
    else if (algorithm == "symbi")
        return std::make_unique<SymBi>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, orders);
    else if (algorithm == "iedyn")
        return std::make_unique<IEDyn>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo);

    // Parallel Version
    else if (algorithm == "parallel_symbi")
        return std::make_unique<Parrllel_SymBi>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, orders, thread_num, auto_tuning);
    else if (algorithm == "parallel_turboflux")
        return std::make_unique<Parallel_TurboFlux>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, thread_num, auto_tuning);
    else if (algorithm == "parallel_graphflow")
        return std::make_unique<Parallel_Graphflow>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, thread_num, auto_tuning);
    else if (algorithm == "parallel_calig")
        return std::make_unique<Parallel_CaLiG>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, thread_num, auto_tuning);
    else if (algorithm == "parallel_newsp")
        return std::make_unique<Parallel_NewSP_Adapter>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo, thread_num, auto_tuning);
    else if (algorithm == "none")
        return std::make_unique<matching>(query_graph, data_graph, max_num_results, print_prep, print_enum, homo);
    throw std::invalid_argument("unknown algorithm: " + algorithm);
}

static bool supported(const std::string& algorithm, const std::string& mode) {
    static const std::set<std::string> modes = {
        "batch", "batch2", "batch3", "batch4", "openmp", "queue", "single",
        "persistent", "taskflow", "batch_all", "versioned", "safe_parallel",
        "safe_tf", "safe_omp", "safe_tf_outer", "safe_omp_outer",
        "safe_tf_rescan", "safe_omp_rescan",
#ifndef PCSM_CPU_ONLY
        "gpu", "gpu_all", "gpu_bfs", "gpu_bfs_single", "gpu_bfs_versioned",
#endif
    };
    static const std::set<std::string> algorithms = {
        "graphflow", "turboflux", "symbi", "sj-tree", "iedyn", "none",
        "parallel_graphflow", "parallel_turboflux", "parallel_symbi",
        "parallel_calig", "parallel_newsp"
    };
    if (!modes.count(mode) || !algorithms.count(algorithm)) return false;
    if (algorithm == "parallel_newsp")
        return mode == "versioned" || mode.starts_with("gpu_bfs");
    if (mode == "safe_parallel" && (algorithm == "parallel_turboflux" || algorithm == "parallel_symbi"))
        return true;
    if (mode.starts_with("safe_")) return algorithm == "parallel_graphflow";
    return true;
}

// The caller forks a fresh child per query. Use its private copy-on-write graph.
static uint64_t run_one_query(
    const std::string& query_path, Graph& data_graph,
    const std::string& algorithm,
    const std::string& update_mode,
    uint max_num_results, bool print_prep, bool print_enum, bool homo,
    size_t thread_num, size_t auto_tuning, uint time_limit,
    const std::vector<std::vector<uint>>& orders, double* search_ms)   // out: incremental-matching time only (excl. copy/preproc)
{
    Graph query_graph {};
    query_graph.LoadFromFile(query_path);

    auto mm = make_matcher(algorithm, query_graph, data_graph, max_num_results, print_prep,
                           print_enum, homo, thread_num, auto_tuning, orders);
    auto* indexed = dynamic_cast<IndexedMatching*>(mm.get());
    if (indexed && update_mode == "safe_parallel") indexed->PrepareSafeQuery();
    else mm->Preprocessing();

    size_t num_v = 0, num_e = 0, unsafe = 0, count = 0, pos_last = 0, neg_last = 0;
    std::atomic_bool reach_time_limit{false};

    auto run = [&]() {
        RunUpdates_InterExecutor(data_graph, mm.get(), num_v, num_e, unsafe, count,
            pos_last, neg_last, reach_time_limit, update_mode, thread_num);
    };
    // Time ONLY the incremental-matching phase (deep copy + preprocessing above
    // are excluded, so the reported time is comparable to single-query mode's
    // "Incremental Matching:" — not polluted by the ~6s LJ graph deep copy).
    auto t_search = std::chrono::high_resolution_clock::now();
    execute_with_time_limit(run, time_limit, reach_time_limit);
    double ms = std::chrono::duration_cast<std::chrono::microseconds>(
        std::chrono::high_resolution_clock::now() - t_search).count() / 1000.0;
    if (search_ms) *search_ms = ms;

    uint64_t pos = 0;
    if (reach_time_limit) return UINT64_MAX;
    size_t p = 0; mm->GetNumPositiveResults(p); pos = p;

    return pos;
}


int main(int argc, char *argv[])
{
    CLI::App app{"App description"};

    std::string query_path = "", initial_path = "", stream_path = "", algorithm = "none";
    std::string query_dir = "", csv_out = "";
    std::string update_mode = "batch3"; // batch, batch2, batch3, batch4, openmp, queue, single
    uint max_num_results = UINT_MAX, time_limit = UINT_MAX, initial_time_limit = UINT_MAX;
    bool print_prep = true, print_enum = false, homo = false, report_initial = true;


    std::vector<std::vector<uint>> orders;
    size_t thread_num = 6;

    size_t auto_tuning = 1;

    app.add_option("-q,--query", query_path, "query graph path");
    app.add_option("--query-dir", query_dir, "directory of query graphs (batch: load data once, run all)");
    app.add_option("--csv-out", csv_out, "append batch results to this CSV file");
    app.add_option("-d,--data", initial_path, "initial data graph path")->required();
    app.add_option("-u,--update", stream_path, "data graph update stream path")->required();
    app.add_option("-a,--algorithm", algorithm, "algorithm");
    app.add_option("--max-results", max_num_results, "max number of results for one edge update");
    app.add_option("--time-limit", time_limit, "time limit for the incremental matching (second)");
    app.add_option("--print-prep", print_prep, "print processing results or not");
    app.add_option("--print-enum", print_enum, "print enumeration results or not");
    app.add_option("--homo", homo, "using graph homomorphism");
    app.add_option("--report-initial", report_initial, "report the result of initial matching or not");
    app.add_option("--initial-time-limit", initial_time_limit, "time limit for the initial matching (second)");
    app.add_option("--orders", orders, "pre-defined matching orders");
    app.add_option("-t,--thread-num", thread_num, "Number of thread that program will use.");
    app.add_option("--auto-tuning", auto_tuning, "Framework will tune the thread number with query vertex");
    app.add_option("-m,--update-mode", update_mode,
        "Update strategy: batch | batch2 | batch3 | batch4 | openmp | queue | "
        "single | persistent | taskflow | batch_all | versioned | safe_parallel | "
        "safe_tf | safe_omp | safe_{tf,omp}_{outer,rescan}"
#ifndef PCSM_CPU_ONLY
        " | gpu | gpu_all | gpu_bfs | gpu_bfs_single | gpu_bfs_versioned"
#endif
    );

    
    CLI11_PARSE(app, argc, argv);
#ifdef PCSM_CPU_ONLY
    if (update_mode.starts_with("gpu")) {
        std::cerr << "GPU modes require a build with PCSM_ENABLE_CUDA=ON\n";
        return 2;
    }
#endif

    const bool available = supported(algorithm, update_mode) && thread_num > 0;
    if (!available) {
        std::cerr << "UNSUPPORTED algorithm=" << algorithm << " mode=" << update_mode
                  << " threads=" << thread_num << '\n';
        if (query_dir.empty()) return 2;
    }

    // ----- Batch mode: --query-dir loads data + stream ONCE, runs all queries -----
    if (!query_dir.empty()) {
        auto t_load = My_Get_Time();
        std::cout << "----------- Batch: loading data once ------------" << std::endl;
        Graph pristine_data {};
        pristine_data.LoadFromFile(initial_path);
        pristine_data.PrintMetaData();
        pristine_data.LoadUpdateStream(stream_path);

        Print_Time("Load data + stream: ", t_load);

        // collect & sort query files
        std::vector<std::string> qfiles;
        for (auto& e : std::filesystem::directory_iterator(query_dir))
            if (e.is_regular_file()) qfiles.push_back(e.path().string());
        std::sort(qfiles.begin(), qfiles.end());
        std::cout << "[batch] " << qfiles.size() << " queries in " << query_dir << std::endl;

        FILE* csv = nullptr;
        if (!csv_out.empty()) {
            csv = fopen(csv_out.c_str(), "a");
            if (!csv) { perror("csv-out"); return 2; }
        }

        for (size_t i = 0; i < qfiles.size(); i++) {
            auto t_q = My_Get_Time();
            std::string qname = std::filesystem::path(qfiles[i]).filename().string();

            if (!available) {
                if (csv) fprintf(csv, "%s,%s,UNSUPPORTED,%s,,%zu\n", query_dir.c_str(),
                                 qname.c_str(), update_mode.c_str(), thread_num);
                continue;
            }
            // Crash isolation: run each query in a forked child. A segfault (a
            // few degenerate queries, e.g. disconnected query graphs, hit a
            // pre-existing bug in the search recursion) kills only the child;
            // the parent records CRASH and continues. The child inherits the
            // already-loaded pristine_data via copy-on-write (no re-parse, no
            // eager deep copy). Result is returned through a pipe.
            int pfd[2];
            if (pipe(pfd) != 0) { perror("pipe"); return 2; }
            pid_t pid = fork();
            if (pid < 0) { perror("fork"); close(pfd[0]); close(pfd[1]); return 2; }
            if (pid == 0) {
                // ---- child ----
                close(pfd[0]);
                double search_ms = 0.0;
                uint64_t pos = run_one_query(qfiles[i], pristine_data,
                    algorithm, update_mode, max_num_results, false, false, homo,
                    thread_num, auto_tuning, time_limit, orders, &search_ms);
                // write "pos search_ms" to the pipe
                char buf[64];
                int n = snprintf(buf, sizeof(buf), "%llu %.1f",
                                 (unsigned long long)pos, search_ms);
                ssize_t w = write(pfd[1], buf, n);
                (void)w;
                close(pfd[1]);
                _exit(0);   // skip C++ static destructors in the child
            }
            // ---- parent ----
            close(pfd[1]);
            // Watchdog: GPU kernels ignore the cooperative reach_time_limit flag
            // (a kernel runs to completion once launched), so the only reliable
            // way to bound a runaway query is to SIGKILL the child. Poll for it
            // up to `time_limit` seconds, then kill. time_limit==UINT_MAX (unset)
            // means no wall clock cap → wait indefinitely.
            int status = 0;
            bool killed_by_watchdog = false;
            if (time_limit != UINT_MAX) {
                double waited = 0.0;
                const double step = 0.2;  // poll every 200ms
                while (true) {
                    pid_t r = waitpid(pid, &status, WNOHANG);
                    if (r == pid) break;            // child exited
                    if (r < 0) break;               // error
                    if (waited >= (double)time_limit) {
                        kill(pid, SIGKILL);
                        waitpid(pid, &status, 0);   // reap
                        killed_by_watchdog = true;
                        break;
                    }
                    struct timespec ts{0, (long)(step * 1e9)};
                    nanosleep(&ts, nullptr);
                    waited += step;
                }
            } else {
                waitpid(pid, &status, 0);
            }
            char buf[64] = {0};
            ssize_t rd = killed_by_watchdog ? 0 : read(pfd[0], buf, sizeof(buf) - 1);
            close(pfd[0]);
            double wall_ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                My_Get_Time() - t_q).count();

            bool crashed = !killed_by_watchdog && (!WIFEXITED(status) || WEXITSTATUS(status) != 0 || rd <= 0);
            uint64_t pos = 0; double search_ms = 0.0;
            if (killed_by_watchdog) { pos = UINT64_MAX; search_ms = (double)time_limit * 1000.0; }
            else if (!crashed) {
                unsigned long long p = 0;
                crashed = sscanf(buf, "%llu %lf", &p, &search_ms) != 2;
                pos = p;
            }
            // wall = copy+preproc+search; search_ms = incremental matching only.
            if (crashed)
                printf("[batch] %4zu/%zu  %-12s  CRASH        (wall=%.0fms sig=%d)\n",
                       i+1, qfiles.size(), qname.c_str(), wall_ms,
                       WIFSIGNALED(status) ? WTERMSIG(status) : -1);
            else if (pos == UINT64_MAX)
                printf("[batch] %4zu/%zu  %-12s  TIMEOUT      (search=%.0fms wall=%.0fms)\n",
                       i+1, qfiles.size(), qname.c_str(), search_ms, wall_ms);
            else
                printf("[batch] %4zu/%zu  %-12s  %15llu  (search=%.0fms wall=%.0fms)\n",
                       i+1, qfiles.size(), qname.c_str(), (unsigned long long)pos, search_ms, wall_ms);
            fflush(stdout);
            if (csv) {
                // cols: dir, query, matches, mode, search_ms, threads
                std::string mcol = crashed ? std::string("CRASH")
                                 : (pos==UINT64_MAX ? std::string("TIMEOUT")
                                                    : std::to_string(pos));
                fprintf(csv, "%s,%s,%s,%s,%.1f,%zu\n", query_dir.c_str(), qname.c_str(),
                        mcol.c_str(), update_mode.c_str(), search_ms, thread_num);
                fflush(csv);
            }
        }
        if (csv) fclose(csv);
        std::cout << "[batch] done." << std::endl;
        return available ? 0 : 2;
    }

    // std::cout << "use " << thread_num << " threads for incresemental matching " << std::endl;
    
    std::chrono::high_resolution_clock::time_point start;

    start = My_Get_Time();
    std::cout << "----------- Loading graphs ------------" << std::endl;
    Graph query_graph {};
    query_graph.LoadFromFile(query_path);
    query_graph.PrintMetaData();

    Graph data_graph {};
    if (update_mode != "taskflow" || algorithm != "parallel_graphflow" ||
        !data_graph.TryLoadStaticGraph(initial_path, thread_num))
        data_graph.LoadFromFile(initial_path);
    data_graph.PrintMetaData();
    Print_Time("Load Graphs: ", start);

    std::cout << "------------ Preprocessing ------------" << std::endl;
    start = My_Get_Time();
    auto mm = make_matcher(algorithm, query_graph, data_graph, max_num_results, print_prep,
                           print_enum, homo, thread_num, auto_tuning, orders);
    auto* indexed = dynamic_cast<IndexedMatching*>(mm.get());
    const bool compact = indexed && update_mode == "safe_parallel";
    if (compact) {
        try { indexed->PrepareSafeQuery(); }
        catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 2; }
    }
    if (!compact || report_initial) mm->Preprocessing();
    Print_Time("Preprocessing: ", start);

    if (report_initial || algorithm == "sj-tree")
    {
        std::cout << "----------- Initial Matching ----------" << std::endl;
        
        start = My_Get_Time();
        auto InitialFun = [&mm]()
        {
            mm->InitialMatching();
        };
        execute_with_time_limit(InitialFun, initial_time_limit, reach_time_limit);
        Print_Time("Initial Matching: ", start);
        
        size_t num_results = 0ul;
        mm->GetNumInitialResults(num_results);
        std::cout << num_results << " matches. \n";

        if (reach_time_limit) return 1;
    }


    {
        // #pragma omp single
        {

        std::cout << "--------- Incremental Matching --------" << std::endl;

        if(auto_tuning == 1){
            std::cout << "auto_tuning on:" << auto_tuning << std::endl;
        }else if(auto_tuning == 0){
            std::cout << "auto_tuning off:" << auto_tuning << std::endl;
            std::cout << "use " << thread_num << " threads for incresemental matching " << std::endl;
        }
        // 




        data_graph.LoadUpdateStream(stream_path);
            
        size_t num_v_updates = 0ul, num_e_updates = 0ul;

            // count unsafe updates
        size_t positive_num_results_last = 0ul, negative_num_results_last = 0ul;
        // size_t positive_num_results_cur = 0ul, negative_num_results_cur = 0ul;
        size_t unsafe_updates = 0ul;
            
        size_t count = 0ul;


        // auto timer = std::chrono::high_resolution_clock::now();
        start = My_Get_Time();

        // Select update strategy (mode variable removed as it's not used)

        try {
            RunUpdates_InterExecutor(
                data_graph, mm.get(), num_v_updates, num_e_updates, unsafe_updates, count,
                positive_num_results_last, negative_num_results_last, reach_time_limit,
                update_mode, thread_num);
        } catch (const std::exception& ex) {
            std::cerr << "Update error: " << ex.what() << '\n';

            return 2;
        }

            Print_Time("Incremental Matching: ", start);

            std::cout << num_v_updates << " vertex updates.\n";
            std::cout << num_e_updates << " edge updates.\n";
            std::cout << unsafe_updates << " unsafe updates.\n";

            size_t positive_num_results = 0ul, negative_num_results = 0ul;
            mm->GetNumPositiveResults(positive_num_results);
            mm->GetNumNegativeResults(negative_num_results);
            std::cout << positive_num_results << " positive matches.\n";
            std::cout << negative_num_results << " negative matches.\n";

            mm->PrintCounter();

            size_t num_edges = 0u, num_vertices = 0ul;
            if (!compact) mm->GetMemoryCost(num_edges, num_vertices);
            std::cout << "\n# edges in index in total: " << num_edges;
            std::cout << "\n# vertices in index in total: " << num_vertices;

            std::cout << "\nPeak Virtual Memory: " << mem::getValue() << " KB";
            std::cout << "\n\n----------------- End -----------------" << std::endl;




        }
    }
}
