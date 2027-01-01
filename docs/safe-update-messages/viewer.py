"""Build the offline interactive timing table from paired.csv after audit.py."""

import csv
import json
from pathlib import Path

html = r"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ParaCOSM · 8v 全量计时</title>
<style>
*{box-sizing:border-box}body{font:15px/1.55 system-ui,sans-serif;color:#14293c;background:#f3f6fa;margin:0}
main{max-width:1350px;margin:auto;padding:3vw}h1{margin:4px 0;font-size:clamp(22px,3vw,36px);line-height:1.2}p{margin:.65em 0;color:#405266}
small{font-size:13px;color:#476175}.brand{font-weight:700;letter-spacing:.15em;color:#096768}
section{display:flex;flex-wrap:wrap;gap:12px;margin:20px 0;align-items:flex-end}
label{display:flex;flex-direction:column;gap:5px;font-size:13px;font-weight:600;flex:1;min-width:132px}
select,input,button,.card,.scroll{font:inherit;color:inherit;background:white;border:1px solid #d2dce6;border-radius:9px}
input,button,select{padding:9px;height:40px;min-width:0}
button{cursor:pointer;font-size:13px;font-weight:650}button:hover{background:#e6f5ef}
.card{padding:12px 16px;flex:1;min-width:145px}b{display:block;font-size:23px;font-weight:650}
.scroll{max-height:65vh;overflow:auto}table{width:100%;border-spacing:0;white-space:nowrap;font-size:14px;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:10px;border-bottom:1px solid #ebeff3}th{position:sticky;top:0;background:#19354b;color:white;z-index:1}
th:nth-child(n+6),td:nth-child(n+6){text-align:right}tr:hover{background:#f1f7ff}
.up{color:#00665a;font-weight:700}.down{color:#a63c17;font-weight:700}.muted{color:#63768a}
i{display:inline-block;width:70px;background:#edf2f5;margin-left:10px;text-align:left;vertical-align:middle}
i em{display:block;height:6px;background:currentColor}td small{display:block}footer{padding:14px 0}
</style>
<main>
<small class="brand">PARACOSM · SAFE UPDATE　/　8V　·　增量连接</small>
<h1>8v 查询耗时　16 与 32 线程</h1>
<p>正式样本共 400 个文件。每个文件对应 4 个算法，每个算法占一行。每项独立测量一次，增量执行限时 1,800 秒。比较时只统计两档线程均成功的配对。 本轮在共享服务器上执行，16 与 32 线程配置的同核其他负载不同。</p>
<section>
<label>数据集<select id="ds"><option value="">全部数据集</option></select></label>
<label>算法<select id="algo"><option value="">全部算法</option></select></label>
<label>文件类型<select id="kind"><option value="">全部类型</option><option value="active">简单且有相关更新</option><option value="empty">无相关更新</option><option value="non_simple">含重边</option><option value="disconnected">非连通</option></select></label>
<label>结果<select id="state"><option value="">全部结果</option><option value="up">32 线程更快</option><option value="down">32 线程更慢</option><option value="long">上轮超时，本轮完成</option><option value="missing">含超时或不支持</option></select></label>
<label>查询编号<input type="search" placeholder="例如 Q_43" id="q"></label>
<label>显示耗时<select id="measure"><option value="ms">增量执行</option><option value="wall">进程总时间</option><option value="search">搜索</option><option value="init">初始化</option><option value="write">写图</option></select></label>
<label>排序<select id="sort"><option value="32">32 线程最慢在前</option><option value="16">16 线程最慢在前</option><option value="slow">加速比从低到高</option><option value="fast">加速比从高到低</option><option value="id">按查询编号</option></select></label>
<button id="focus">查看上轮超时项</button><button id="reset">重置</button>
</section>
<section id="summary"></section>
<p><small id="counts"></small></p>
<div class="scroll"><table>
<thead><tr><th>数据集</th><th>查询 · 形状</th><th>清单 rank</th><th>文件类型</th><th>算法</th><th>相关更新</th><th>16 线程 (ms)</th><th>32 线程 (ms)</th><th>加速比</th></tr></thead>
<tbody id="rows"></tbody></table></div>
<footer><small>加速比为 16 线程时间除以 32 线程时间。累计加速比用时间之和计算。条形长度按当前筛选内最长时间归一化。进程总时间包含数据加载，搜索和写图可重叠。缺失值用横线标出。含重边文件由原加载器保留首条边。把鼠标移到编号上可查看文件路径。</small></footer>
</main>
<script>
const data=__DATA__;
const el=id=>document.getElementById(id),val=id=>el(id).value;
const cat={active:"有相关更新",empty:"无相关更新",non_simple:"含重边",disconnected:"非连通"};
for(const [id,key] of [['ds','dataset'],['algo','algorithm']])
 for(const a of new Set(data.map(r=>r[key])))el(id).add(new Option(a,a));
function show(){
 const key=val('measure'),mode=val('state'),order=val('sort'),q=val('q').trim().toUpperCase().replace(/^Q_?/,'');
 const figure=(r,t)=>r['status_'+t]==='OK'&&r[key+'_'+t]!==''?Number(r[key+'_'+t])*(key==='wall'?1000:1):null;
 const list=[];
 for(const r of data){
  if(val('ds')&&r.dataset!==val('ds')||val('algo')&&r.algorithm!==val('algo')||val('kind')&&r.category!==val('kind')||q&&r.q!=='Q_'+q)continue;
  const x=figure(r,16),y=figure(r,32),both=x!==null&&y!==null,z=both&&y>0?x/y:null;
  if(mode==='up'&&!(both&&x>y)||mode==='down'&&!(both&&x<y)||mode==='long'&&(!both||r.previous_16!=='TIMEOUT'||r.previous_32!=='TIMEOUT')||mode==='missing'&&r.status_16==='OK'&&r.status_32==='OK')continue;
  list.push({r,x,y,both,z});
 }
 list.sort((a,b)=>order==='id'?a.r.dataset.localeCompare(b.r.dataset)||a.r.q.localeCompare(b.r.q,'en',{numeric:true}):order==='slow'?(a.z??Infinity)-(b.z??Infinity):order==='fast'?(b.z??-1)-(a.z??-1):order==='16'?(b.x??-1)-(a.x??-1):(b.y??-1)-(a.y??-1));
 const valid=list.filter(d=>d.both),n=valid.length,wins=valid.filter(d=>d.x>d.y).length;
 const sum=k=>valid.reduce((s,d)=>s+d[k],0),X=sum('x'),Y=sum('y'),ratio=z=>z===null?'—':z.toFixed(3)+'×';
 const fmt=x=>x.toLocaleString('en-US',{maximumFractionDigits:4});
 const maximum=Math.max(0.00001,...list.map(d=>Math.max(d.x||0,d.y||0)));
 el('summary').innerHTML=[['可比配对',n+' / '+list.length],['32 线程更快',n?(100*wins/n).toFixed(1)+'%':'—'],['16 线程累计',n?fmt(X/1000)+' s':'—'],['32 线程累计',n?fmt(Y/1000)+' s':'—'],['累计加速比',ratio(Y?X/Y:null)]].map(([a,b])=>'<div class="card"><small>'+a+'</small><b>'+b+'</b></div>').join('');
 const count=s=>list.reduce((v,d)=>v+Number(d.r.status_16===s)+Number(d.r.status_32===s),0);
 el('counts').textContent=new Set(list.map(d=>d.r.path)).size+' 个文件　·　'+count('OK')+' 次完成　·　'+count('TIMEOUT')+' 次超时　·　'+count('UNSUPPORTED')+' 次不支持';
 const cell=(x,s)=>x===null?({TIMEOUT:'超时',UNSUPPORTED:'不支持'}[s]||'—'):fmt(x)+'<i><em style="width:'+100*x/maximum+'%"></em></i>';
 el('rows').innerHTML=list.map(({r,x,y,z})=>'<tr><td>'+r.dataset+'</td><td title="'+r.path+'">'+r.q+' · '+r.kind+(r.previous_16==='TIMEOUT'?'<small>上轮超时</small>':'')+'</td><td>'+r.rank+'</td><td>'+cat[r.category]+'</td><td>'+r.algorithm+'</td><td>'+(r.applied===''?'—':fmt(+r.applied))+'</td><td>'+cell(x,r.status_16)+'</td><td>'+cell(y,r.status_32)+'</td><td class="'+(z===null||z===1?'muted':z>1?'up':'down')+'">'+ratio(z)+'</td></tr>').join('')||'<tr><td colspan="9">没有符合条件的配置</td></tr>';
 document.querySelector('.scroll').scrollTop=0;
}
document.querySelectorAll('input, select').forEach(e=>e.oninput=show);
el('reset').onclick=()=>{document.querySelectorAll('select').forEach(e=>e.selectedIndex=0);el('q').value='';show()};
el('focus').onclick=()=>{el('reset').onclick();el('state').value='long';show()};
show();
</script></html>"""
with open("paired.csv") as f:
    records = list(csv.DictReader(f))
assert all(
    set(r["path"]) <= set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_./-")
    for r in records
)
Path("8v.html").write_text(
    html.replace("__DATA__", json.dumps(records, separators=(",", ":")).replace("<", r"\u003c")),
    encoding="utf-8",
)
