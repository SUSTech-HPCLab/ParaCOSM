"""Insert phase clocks into standalone builds. No change to which edges are searched."""
from pathlib import Path
import sys
keys=['layout','plan','filter','pack','alloc','reserve','refine_ms']
for arg in sys.argv[1:]:
    s=Path(arg+'.cpp').read_text()
    anchors=['        bool closeCycles =','        std::vector<uint> selected;',
             '        const size_t grain = threads >= 24','        const size_t parts = std::clamp<size_t>(threads',
             '        auto reserveBlock =','        if (delta.runs)\n            refine(rows, delta, types, threads);',
             '        std::ofstream trace;']
    start=s.index('        Projection projection(')
    for tag,anchor in zip(keys,anchors):
        i=s.index(anchor,start)
        s=s[:i]+'        auto tic_'+tag+' = Clock::now();\n'+s[i:]
    a=s.index('        double init_ms = ms(t0);',start)
    clock='''        auto lap = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b-a).count();
        };
        std::cout << "Parallel"'''
    last='t0'
    for tag in keys:
        clock+='\n                  << " '+tag+'=" << lap('+last+', tic_'+tag+')'
        last='tic_'+tag
    clock+=' << "\\n";\n'
    s=s[:a]+clock+s[a:]
    Path('phase_'+arg+'.cpp').write_text(s)
Path('phase_export.py').write_text(Path('export.py').read_text().replace('writers exe','writers '+' '.join(keys)+' exe'))
