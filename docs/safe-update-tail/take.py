"""Generate a diagnostic binary. Only query memory placement, never migrate pages."""

from pathlib import Path

s = Path("safe_updates.cpp").read_text()
s = s.replace(
    "struct Probe {",
    """struct IndexStats {
    uint64_t looked = 0, hits = 0, queries = 0, local = 0, unknown = 0;
    std::vector<int> nodes;
    unsigned own = 0;
    uintptr_t first = 0, size = 0;
    void snapshot(const uint *address, size_t count) {
        if (!address) return;
        own = currentNode();
        size = sysconf(_SC_PAGESIZE);
        first = uintptr_t(address)/size;
        const auto n = uintptr_t(address+count-1)/size + 1 - first;
        nodes.resize(n);
        std::vector<void*> pages(n);
        for(size_t i=0;i<n;++i) pages[i]=reinterpret_cast<void*>((first+i)*size);
        if (syscall(SYS_move_pages,0,n,pages.data(),nullptr,nodes.data(),0)<0)
            std::abort();
    }
    void record(const uint *address) {
        ++looked;
        if ((looked & 127) != 1) return;
        ++queries;
        int n = nodes.at(uintptr_t(address)/size-first);
        unknown += n < 0;
        local += n == int(own);
    }
};
static thread_local IndexStats stats;
struct Probe {""",
)
s = s.replace(
    "            const uint info = projected[u];",
    """            stats.record(projected+u);
            const uint info = projected[u];""",
).replace(
    "                size_t n = info >> 16;",
    """                ++stats.hits;
                size_t n = info >> 16;""",
)
s = s.replace(
    "            worker.pool =",
    """            stats.snapshot(worker.projected, rows.vertices);
            worker.pool =""",
)
s = s.replace(
    "        }\n        Helpers helpers;",
    """            std::fprintf(stderr,"READ %d %u %lu %lu %lu %lu %lu\\n",tid,stats.own,stats.looked,stats.hits,stats.queries,stats.local,stats.unknown);
        }
        Helpers helpers;""",
)
assert s.count("stats.snapshot(") == 1 and s.count("stats.record(") == 1 and s.count("++stats.hits") == 1
Path("readcheck.cpp").write_text(s)
