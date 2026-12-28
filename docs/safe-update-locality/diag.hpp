// Search-only software samples. Query page locations, never move pages.
#include <sys/syscall.h>
#include <cstdio>
struct PageMap {
    uintptr_t first;
    size_t size;
    std::vector<int> pages;
    PageMap(const uint *p, size_t words, const char *name) {
        size = sysconf(_SC_PAGESIZE);
        first = reinterpret_cast<uintptr_t>(p) / size;
        if (!words) return;
        const size_t last = reinterpret_cast<uintptr_t>(p + words - 1) / size;
        pages.resize(last - first + 1);
        std::vector<void*> a(pages.size());
        for (size_t i = 0; i < pages.size(); ++i)
            a[i] = reinterpret_cast<void*>((first+i)*size);
        if (syscall(SYS_move_pages,0,a.size(),a.data(),nullptr,pages.data(),0)<0) {
            perror("move_pages query"); std::abort();
        }
        for (int node = -1; node < 32; ++node) {
            size_t n=0;
            for (int place:pages) n+=node<0?place<0:place==node;
            if(n) std::fprintf(stderr,"PAGES %s %d %zu\n", name,node,n);
        }
    }
    int at(const uint *p) const { return pages.at(reinterpret_cast<uintptr_t>(p)/size-first); }
};
struct Sample {
    const PageMap *meta, *edges, *mask;
    int node;
    uint seed;
    size_t n[3]{}, far[3]{}, unknown[3]{};
    size_t ranges = 0, entries = 0, shortRows = 0, low = 0, cross = 0;
    bool take() {
        seed = seed * 1664525u + 1013904223u;
        return (seed >> 27) == 0;
    }
    void touch(int k,int place) {
        ++n[k]; unknown[k]+=place<0; far[k]+=place>=0 && place!=node;
    }
    void span(uint v,const uint *off,const uint *target) {
        if (!take()) return;
        ++ranges;
        touch(0,meta->at(off));
        low+=v<100000;
        size_t len=off[1]-off[0];
        entries+=len;
        shortRows+=len<=2;
        cross+=(reinterpret_cast<uintptr_t>(off)&63)==60;
        if (len) touch(1,edges->at(target+off[0]));
    }
    void report() const {
        std::fprintf(stderr, "SAMPLE %d %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu\n",
            node,n[0],far[0],unknown[0],n[1],far[1],unknown[1],n[2],far[2],unknown[2],entries,shortRows,low,cross);
    }
};
static thread_local Sample *localSample;
