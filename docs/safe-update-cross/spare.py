# Diagnostic runs use eight unused cores per socket, sixteen per team.
# Keep these measurements separate from the one-socket 16T runs.
from pathlib import Path
s=Path('screen.py').read_text()
s=s.replace('(node+i//16)*48+(i%16)*2','(node+i//8)*48+32+(i%8)*2')
s=s.replace('def hashkey(r):', '''assert ts=='16'
rows.sort(key=lambda r: int(r['rank']))
def hashkey(r):''')
s=s.replace('rows.sort(key=lambda r:(int(r[\'rank\']),hashkey(r)))',"""rows.sort(key=lambda r:(-int(r['rank']), hashkey(r)))""")
exec(compile(s,'screen.py','exec'))
