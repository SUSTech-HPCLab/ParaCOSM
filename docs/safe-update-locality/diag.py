from pathlib import Path
import sys
for exe in sys.argv[1:]:
    src=Path(exe+'.cpp').read_text()
    src='#include <vector>\n#include <cstdint>\n#include <cstdlib>\n#include <unistd.h>\n'+Path('diag.hpp').read_text().replace('uint ', 'unsigned ')+src
    view='struct ReadRows' in src
    idx=src.index('struct ReadRows' if view else 'struct Rows')
    i=src.index('        return {targets',src.index('neighbors(uint',idx))
    src=src[:i]+('        if (localSample) localSample->span(v,off,targets'+('' if view else '.get()')+');\n')+src[i:]
    j=src.index('        const size_t bands =')
    src=src[:j]+'''        PageMap meta(rows.offsets.get(),rows.vertices*rows.stride,"offsets");
        PageMap adjPages(rows.targets.get(),rows.offsets[rows.vertices*rows.stride-1],"targets");
        PageMap mask(rows.masks.get(),rows.masks?rows.vertices:0,"mask");
'''+src[j:]
    src=src.replace('            worker.home = home;', '''            Sample monitor{&meta,&adjPages,&mask,int(currentNode()),uint(tid+41)};
            localSample = &monitor;
            worker.home = home;''')
    src=src.replace('        uint32_t have = rows.masks[v];','''        if (localSample && localSample->take()) localSample->touch(2,localSample->mask->at(&rows.masks[v]));
        uint32_t have = rows.masks[v];''')
    src=src.replace('        }\n        Helpers helpers;', '            monitor.report();\n            localSample = nullptr;\n        }\n        Helpers helpers;')
    assert src.count('monitor.report()')==1
    Path('sample_'+exe+'.cpp').write_text(src)
