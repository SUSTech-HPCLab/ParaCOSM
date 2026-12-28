import subprocess,sys
from pathlib import Path
s=Path(sys.argv[1]).read_text().split('<script>')[1].split('</script>')[0]
pre="""let el={};const document={getElementById:k=>(el[k]??={value:({scope:'all',threads:'32',field:'ms',sort:'low'})[k]||''})};"""
post="""
const assert=require('node:assert/strict')
console.log(data.length,sel.length,JSON.stringify(summarize(sel)))
for(const scope of ['all','test','pilot','multi','novel']){
 for(const d of ['AZ','LJ','LS','OK','']){
  for(const m of ['ms','write','search','span_ms','init']){
   $('scope').value=scope;$('ds').value=d;$('field').value=m;update()
   assert(!/NaN|undefined|Infinity/.test(['totals','scatter','bars','items','matrix'].map(k=>$(k).innerHTML).join('')))
   assert(sel.every(r=>r.valid===(scope==='multi'?'non_simple':'ok')))
   assert(sel.every(r=>scope!=='novel'||(r.rank>=10&&r.rank===r.class_rank)))
  }
 }
}
$('scope').value='all';$('ds').value='AZ';$('query').value=data[0].q;update()
assert(visible.every(x=>x.q===data[0].q&&x.ds==='AZ'))
console.log('dashboard checks passed')
"""
subprocess.run(['node'],input=pre+s+post,text=True,check=True)
