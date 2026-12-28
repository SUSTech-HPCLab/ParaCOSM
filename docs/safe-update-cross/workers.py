"""Generate probes of worker finish times and a static, equal-chunk control."""
from pathlib import Path
s=Path('candidate.cpp').read_text()
mark='        std::cout << "Parallel applied=" << applied << " active="'
assert s.count(mark)==1
s=s.replace(mark,'''        std::cout << "Parallel load_ms=";
        for (size_t k = 0; k < threads; ++k)
            std::cout << (k ? "," : "") << timing[k].search;
        std::cout << " chunk_jobs=";
        for (size_t k = 0; k < threads; ++k)
            std::cout << (k ? "," : "") << jobs[k];
        std::cout << "\\n";
'''+mark)
Path('sharing.cpp').write_text(s)
assert s.count('if (spent >= (level ? 256u : 512u)')==1
s=s.replace('if (spent >= (level ? 256u : 512u)', 'if (false && spent >= (level ? 256u : 512u)')
Path('queues.cpp').write_text(s)
i=s.index('            bool reverse = false;\n            while (!stop) {')
j=s.index('                // Irrevocable claim:',i)
s=s[:i]+'''            const bool reverse = false;
            for (size_t chunk = chunks * tid / team;
                 chunk < chunks * (tid + 1) / team && !stop; ++chunk) {
                lane = chunk / (band / grain);
'''+s[j:]
Path('equal.cpp').write_text(s)
driver=Path('screen.py').read_text()
assert driver.count('(node+i//16)*48+(i%16)*2')==1
driver=driver.replace('(node+i//16)*48+(i%16)*2','(node+i//8)*48+32+(i%8)*2').replace('def hashkey(r):',"assert ts=='32' and os.getenv('LANES')=='0,4'\ndef hashkey(r):")
Path('workrun.py').write_text(driver)
Path('workexport.py').write_text(Path('export.py').read_text().replace('writers exe','writers load_ms chunk_jobs exe'))

# Additional control. Reserve the physical writes for the joint fallback
# team after the search in each version. A static owner may still have
# unclaimed chunks when the first potential writer arrives.
for src in ['equal','queues','sharing']:
    code=Path(src+'.cpp').read_text()
    x=code.index('            worker.retire(domains, team, [&] {')
    y=code.index('            });',x)+len('            });')
    code=code[:x]+'            worker.retire(domains, team, [] {});'+code[y:]
    Path(src+'sync.cpp').write_text(code)
