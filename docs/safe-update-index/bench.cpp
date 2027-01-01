// Benchmark entry point. Load a local, trusted pack.cpp cache outside the timer.
#include "utils/globals.h"
#include "matching_executor/Parallel_TurboFlux/parallel_turboflux.h"
#include "matching_executor/Parallel_SymBi/parallel_symbi.h"
#ifdef SAFE_PROFILES
#include "matching_executor/Parallel_CaLiG/parallel_calig_class.h"
#include "matching_executor/Parallel_NewSP/newsp_adapter.h"
#endif
#include <memory>
#include <sys/resource.h>
#include <sys/wait.h>
#include <cerrno>
#include <omp.h>
#include "graph_storage/graph.h"
#include "matching_executor/Parallel_GraphFlow/parallel_graphflow.h"
#include "core/inter_executor/inter_executor.h"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <stdexcept>
#include <climits>
#include <cstdlib>
#include <unistd.h>
#include <sys/mman.h>
#include <fcntl.h>

struct Resident : Graph {
    void load(const char *path, size_t limit) {
        int fd=open(path,O_RDONLY);
        if(fd<0) throw std::runtime_error("cache open");
        auto bytes=lseek(fd,0,SEEK_END);
        auto start=static_cast<uint*>(mmap(nullptr,bytes,PROT_READ,MAP_PRIVATE,fd,0));
        close(fd);
        if(start==MAP_FAILED) throw std::runtime_error("cache map");
        auto p=start;
        if(*p++!=0x53414645) throw std::runtime_error("cache format");
        auto nv=*p++;
        edge_count_=*p++;
        vlabel_count_=*p++;
        elabel_count_=*p++;
        size_t count=*p++;
        vlabels_.assign(p,p+nv);p+=nv;
        hash_adj_.resize(nv); neighbors_.resize(nv);elabels_.resize(nv);
        for(uint i=0;i<nv;++i){
            auto n=*p++;
            neighbors_[i].reserve(*p++);
            elabels_[i].reserve(*p++);
            neighbors_[i].assign(p,p+n);p+=n;
            elabels_[i].assign(p,p+n);p+=n;
        }
        if((p+count*3-start)*sizeof(uint)!=size_t(bytes)||limit>count)
            throw std::runtime_error("cache size or prefix");
        if(limit) count=limit;
        updates_vec_.reserve(count);
        for(size_t i=0;i<count;++i,p+=3)
            updates_vec_.emplace_back('e',true,p[0],p[1],p[2]);
        munmap(start,bytes);
    }
};
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now()-start).count();
}

// The comparison build may predate the wide Safe Update accessor.
template<class Matcher>
std::string positiveText(const Matcher &engine, size_t legacy) {
    if constexpr (requires { engine.PositiveResultsText(); })
        return engine.PositiveResultsText();
    return std::to_string(legacy);
}

static int trial(Resident& g, char **argv) {
    Graph q;
    q.LoadFromFile(argv[2]);
    const unsigned t = std::stoul(argv[3]);
    omp_set_num_threads(t);
    const std::string algorithm(argv[7]), mode(argv[6]);
    const auto begin = Clock::now();
    std::unique_ptr<matching> m;
    if (algorithm == "tf")
        m = std::make_unique<Parallel_TurboFlux>(q,g,UINT_MAX,false,false,false,t,0);
    else if (algorithm == "sb")
        m = std::make_unique<Parrllel_SymBi>(q,g,UINT_MAX,false,false,false,std::vector<std::vector<uint>>{},t,0);
#ifdef SAFE_PROFILES
    else if (algorithm == "ns")
        m = std::make_unique<Parallel_NewSP_Adapter>(q,g,UINT_MAX,false,false,false,t,0);
    else if (algorithm == "cg")
        m = std::make_unique<Parallel_CaLiG>(q,g,UINT_MAX,false,false,false,t,0);
#endif
    else if (algorithm == "gf")
        m = std::make_unique<Parallel_Graphflow>(q,g,UINT_MAX,false,false,false,t,0);
    else return 2;
    std::cout << "PREP input=" << g.updates_vec_.size() << std::endl;
#ifdef INDEXED_SAFE
    if (mode == "safe_parallel" && algorithm != "gf") dynamic_cast<IndexedMatching&>(*m).PrepareSafeQuery();
    else
#endif
        m->Preprocessing();
    const auto prep = elapsed(begin);
    size_t edges=0, changed=0, pos=0, neg=0, vertices=0, count=0;
    std::atomic_bool stop{false};
    std::cout << std::setprecision(12) << "READY prep=" << prep << std::endl;
    alarm(std::stoul(argv[5]));
    const auto start = Clock::now();
    InterExecutor exec(g,m.get());
    if (mode == "batch3") exec.BatchUpdates3(vertices,edges,changed,count,pos,neg,stop);
    else if (mode == "safe_parallel") exec.SafeUpdates(edges,changed,pos,neg,stop,t,mode);
    else return 2;
    auto ms = elapsed(start);
    alarm(0);
    size_t p,n;
    m->GetNumPositiveResults(p);
    m->GetNumNegativeResults(n);
    if (p!=pos || n!=neg || edges!=g.updates_vec_.size()) return 3;
    rusage r{};
    getrusage(RUSAGE_SELF,&r);
    std::cout << "DONE ms=" << ms << " edges=" << edges << " changed=" << changed
              << " pos=" << positiveText(*m, pos) << " neg=" << neg << " final=" << g.NumEdges()
              << " rss_kb=" << r.ru_maxrss << std::endl;
    std::_Exit(0);
}


// Keep one pristine graph per lane. The parent never starts an OpenMP
// team. Only a fresh child creates a matcher, starts workers and writes rows.
int main(int argc, char **argv) {
    if (argc != 8) return 2;
    Resident g;
    g.load(argv[1], std::stoull(argv[4]));
    if (std::string(argv[2]) != "--resident") return trial(g, argv);
    std::string query, threads, algorithm;
    std::cout << "LOADED" << std::endl;
    while (std::cin >> query >> threads >> algorithm) {
        const auto start = Clock::now();
        pid_t pid = fork();
        if (pid < 0) return 4;
        if (pid == 0) {
            alarm(120);
            argv[2] = query.data();
            argv[3] = threads.data();
            argv[7] = algorithm.data();
            std::_Exit(trial(g, argv));
        }
        int status;
        while (waitpid(pid, &status, 0) < 0)
            if (errno != EINTR) return 5;
        const int code = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
        std::cout << "EXIT " << code << ' ' << elapsed(start) << std::endl;
    }
    std::_Exit(0);
}
