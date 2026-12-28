import csv,json,subprocess,sys
from pathlib import Path
s=Path(sys.argv[1]).read_text().split('<script>')[1].split('</script>')[0]
pre="""let el={};const document={getElementById:k=>(el[k]??={value:({scope:'test',threads:'32',field:'ms',sort:'low'})[k]||''})};"""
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
assert(visible.length>0)
$('query').value=''
$('field').value='ms'
let count=0
for(const r of summary){
 if(r.group==='normalized_test')continue
 $('scope').value=({simple:'all',normalized:'multi',test_empty:'test',test_active:'test'})[r.group]||r.group
 $('active').value=({test_empty:'no',test_active:'yes'})[r.group]||''
 $('ds').value=r.ds
 $('size').value=r.size==='all'?'':r.size
 for(const t of ['16','32']){
  $('threads').value=t
  update()
  const v=summarize(sel)
  for(const [field,col] of Object.entries({n:'n',old:'old'+t+'_complete',new:'new'+t+'_complete',both:'speed'+t+'_pairs',wins:'speed'+t+'_wins',nscale:'scale_new_pairs',speed:'speed'+t+'_ratio',scale:'scale_new_ratio'})){
   const where=[r.group,r.ds,r.size,t,field,v[field],r[col]].join(' ')
   if(r[col]==='') assert.equal(v[field],field==='wins'&&v.both===0?0:null,where)
   else assert(v[field]!=null&&Math.abs(v[field]-Number(r[col]))<1e-6,where)
  }
  count++
 }
}
console.log('dashboard checks passed',count,'group and thread combinations')
"""
with Path(sys.argv[1]).with_name('summary.csv').open() as stream:
    summary=list(csv.DictReader(stream))
subprocess.run(['node'],input=pre+s+'\nconst summary='+json.dumps(summary)+';\n'+post,text=True,check=True)
