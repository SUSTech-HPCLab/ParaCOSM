// Benchmark entry point. Load a local, trusted pack.cpp cache outside the timer.
#include "utils/globals.h"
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
        neighbors_.resize(nv);elabels_.resize(nv);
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
int main(int argc,char **argv) {
    if (argc!=7) return 2;
    Resident g;
    g.load(argv[1],std::stoull(argv[4]));
    Graph q;
    q.LoadFromFile(argv[2]);
    const unsigned t=std::stoul(argv[3]);
    Parallel_Graphflow gf(q,g,UINT_MAX,false,false,false,t,0);
    gf.Preprocessing();
    size_t edges=0,changed=0,pos=0,neg=0;
    std::atomic_bool stop{false};
    std::cout<<"READY input="<<g.updates_vec_.size()<<std::endl;
    alarm(std::stoul(argv[5]));
    auto begin=std::chrono::steady_clock::now();
    InterExecutor exec(g,&gf);
    exec.SafeUpdates(edges,changed,pos,neg,stop,t,argv[6]);
    auto end=std::chrono::steady_clock::now();
    alarm(0);
    size_t p,n;
    gf.GetNumPositiveResults(p);gf.GetNumNegativeResults(n);
    if(p!=pos||n!=neg||edges!=g.updates_vec_.size())return 3;
    std::cout<<std::setprecision(12)<<"DONE ms="<<std::chrono::duration<double,std::milli>(end-begin).count()
             <<" edges="<<edges<<" changed="<<changed<<" pos="<<pos<<" neg="<<neg<<" final="<<g.NumEdges()<<std::endl;
    // One process per trial. The engine has returned and its trace is
    // closed. Reclaim the input graph at process exit instead of freeing
    // millions of independent vector allocations outside the timer.
    std::_Exit(0);
}
