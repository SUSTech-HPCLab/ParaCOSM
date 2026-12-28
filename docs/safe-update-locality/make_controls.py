from pathlib import Path
base=Path('base.cpp').read_text()
s=Path('safe_updates.cpp').read_text()
view=s[s.index('// Borrow the packed adjacency'):s.index('struct Probe {')]
part=base[base.index('struct Probe {'):base.index('struct ResetLayer {')]
part=part.replace('    const Rows &rows;', '    ReadRows rows;').replace('rows.offsets.get()', 'rows.offsets')
assert 'ReadRows rows;' in part
Path('viewonly.cpp').write_text(base[:base.index('struct Probe {')]+view+part+base[base.index('struct ResetLayer {'):])
assert 'rows.vertices <= (1u << 21)' in s
Path('twokey.cpp').write_text(s.replace('rows.vertices <= (1u << 21)','false'))

marker='if (step.back.size() == 2 && d + 2 >= plan.size()'
assert s.count(marker)==1
Path('rescan.cpp').write_text(s.replace(marker,'if (false && step.back.size() == 2 && d + 2 >= plan.size()'))
