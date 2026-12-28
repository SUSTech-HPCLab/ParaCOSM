"""Build a diagnostic that searches one anchor per 4096 accepted edges.
All replay steps still occur. This is deliberately NOT an answer-producing variant.
"""
from pathlib import Path
import sys
metrics=['calls','visited','backchecks','segments','probes','sampled']
for source in sys.argv[1:]:
    s=Path(source+'.cpp').read_text()
    def change(match,replacement):
        global s
        assert s.count(match)==1,match
        s=s.replace(match,replacement)
    change('struct Probe {','struct Probe {\n    mutable uint64_t '+', '.join(x+'=0' for x in metrics)+';')
    change('    uint degree(uint v, uint slot) const {','    uint degree(uint v, uint slot) const {\n        ++probes;')
    change('            if (links[p].edge == edge)\n                n += runs[p].count;', '            if ((++segments, links[p].edge == edge))\n                n += runs[p].count;')
    change('    bool adjacent(uint u, uint v, uint slot) const {','    bool adjacent(uint u, uint v, uint slot) const {\n        ++backchecks;')
    change('    void typedDfs(uint32_t bound, uint32_t pending) {','    void typedDfs(uint32_t bound, uint32_t pending) {\n        ++calls;')
    change('            if (!(rows.masks[v] & (1u << role)))','            ++visited;\n            if (!(rows.masks[v] & (1u << role)))')
    change('        std::vector<size_t> jobs(threads);','        uint64_t '+', '.join(x+'=0' for x in metrics)+';\n        std::vector<size_t> jobs(threads);')
    change('                    counts[j] = indexed ?', '''                    if (j % 4096 != 2048) {
                        counts[j] = 0;
                        ++done;
                        continue;
                    }
                    ++worker.sampled;
                    counts[j] = indexed ?''')
    change('            jobs[tid] = done;','#pragma omp critical\n            {\n'+''.join(f'                {m} += worker.{m};\n' for m in metrics)+'            }\n            jobs[tid] = done;')
    change('        Helpers helpers;', '        std::cout << "Parallel"'+''.join(f' << " {x}=" << {x}' for x in metrics)+' << "\\n";\n        Helpers helpers;')
    Path('sample_'+source+'.cpp').write_text(s)
