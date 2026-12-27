"""Build a diagnostic copy with an external perf gate around the search team."""
from pathlib import Path
for name in ('base','safe_updates'):
    src=Path(name+'.cpp').read_text()
    code='''#include <fcntl.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
// Control is consumed only by the optional instrumented binary.
struct PerfGate {
    int ctl = -1, ack = -1;
    PerfGate() {
        if (const char *file = std::getenv("PCSM_PERF_CTL")) {
            ctl = open(file, O_WRONLY);
            ack = open(std::getenv("PCSM_PERF_ACK"), O_RDONLY);
            if (ctl < 0 || ack < 0) std::abort();
        }
    }
    void send(const char *action) {
        if (ctl < 0) return;
        const auto n = std::strlen(action);
        if (write(ctl, action, n) != ssize_t(n)) std::abort();
        char reply[32]{};
        if (read(ack, reply, sizeof(reply)) < 3 || std::strncmp(reply, "ack", 3)) std::abort();
    }
    ~PerfGate() { if (ctl >= 0) { close(ctl); close(ack); } }
};
'''
    marker='        auto unclaimed = [](const auto &flag)'
    assert src.count(marker)==1
    i=src.index('#pragma omp parallel',src.index(marker))
    j=src.index('        Helpers helpers;',i)
    src=src[:i]+'''        PerfGate perfGate;
        perfGate.send("enable\\n");
        const auto perfStart = Clock::now();
'''+src[i:j]+'''        const double region = ms(perfStart);
        perfGate.send("disable\\n");
        std::fprintf(stderr, "team_ms=%.9f\\n", region);
'''+src[j:]
    Path('pmu_'+name+'.cpp').write_text(code+src)
