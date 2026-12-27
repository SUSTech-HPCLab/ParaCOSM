import sys
from pathlib import Path

for arg in sys.argv[1:]:
    s = Path(arg + ".cpp").read_text()
    i = s.index("struct ReadRows {")
    s = (
        s[:i]
        + """struct Profile {
    uint seed=3, leaf=0, empty=0, noHead=0, total=0, small=0;
    uint byID[8]{};
    bool take(){seed=seed*1664525u+1013904223u;return (seed>>25)==0;}
};
thread_local Profile prof;
"""
        + s[i:]
    )
    s = s.replace(
        "auto off = offsets + stride * v + label;",
        """auto off = offsets + stride * v + label;
        if (prof.take()) {
            prof.total++;
            prof.byID[std::min(7u,v>>15)]++;
            prof.small+=off[1]-off[0]<255;
        }""",
    )
    s = s.replace(
        "if (unknown.empty() && head[u] == none)",
        """if (prof.take()) {
            prof.leaf++;
            prof.empty+=unknown.empty();
            prof.noHead+=head[u]==none;
        }
        if (unknown.empty() && head[u] == none)""",
    )
    s = s.replace(
        "        Helpers helpers;",
        """        for (int k=0;k<threads;++k) std::cerr<<"FIN "<<k<<" "<<timing[k].search<<" "<<jobs[k]<<" "<<loads[k]<<"\\n";
        Helpers helpers;""",
    )
    s = s.replace(
        "            worker.home = home;",
        """            prof.seed=tid+41;
            worker.home = home;""",
    )
    s = s.replace(
        "                const size_t end = std::min((chunk + 1) * grain, selected.size());",
        """                const size_t end = std::min((chunk + 1) * grain, selected.size());
                auto beginChunk=Clock::now();""",
    )
    s = s.replace(
        "                    ++done;\n                }",
        """                    ++done;
                }
                if(ms(beginChunk)>.5) std::fprintf(stderr,"COST %d %zu %.4f %.4f\\n",tid,chunk,ms(t0),ms(beginChunk));""",
    )
    s = s.replace(
        "            jobs[tid] = done;",
        """            std::fprintf(stderr,"HIST %d %u %u %u %u %u %u %u %u %u %u %u %u %u\\n",tid,prof.total,prof.leaf,prof.empty,prof.noHead,prof.small,prof.byID[0],prof.byID[1],prof.byID[2],prof.byID[3],prof.byID[4],prof.byID[5],prof.byID[6],prof.byID[7]);
            jobs[tid] = done;""",
    )
    Path("diag_" + arg + ".cpp").write_text(s)
