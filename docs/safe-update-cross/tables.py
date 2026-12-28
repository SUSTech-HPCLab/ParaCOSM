"""Render the full cross-dataset tables from exported measurements."""
from pathlib import Path
from summarize import read,key,save,stats,subsets,collapse,columns,times
import sys

p=sys.argv[1] if len(sys.argv)>1 else ''
names={'AZ':'Amazon','LJ':'LiveJournal','LS':'LSBench','OK':'Orkut-R'}
lines=[]
def put(line=''):
    lines.append(line)
def cells(*vals):
    put('| '+' | '.join(map(str,vals))+' |')
def header(*cols):
    put()
    cells(*cols)
    cells('---',*['---:']*(len(cols)-1))
def number(x,digits=2,unit=''):
    return '—' if x in ('',None) else f'{float(x):,.{digits}f}'+unit
def factor(x):
    return number(x,2,'×')
def both(a,b,digits=2):
    return number(a,digits)+' → '+number(b,digits) if a not in ('',None) else '—'
def count(r,t):
    return str(r['old'+t+'_complete'])+' → '+str(r['new'+t+'_complete'])
def ratio(r,tag):
    return f"{factor(r.get(tag+'_ratio'))} ({r[tag+'_pairs']})"
def records(f):
    return {(r['ds'],r['group'],str(r['size'])):r for r in read(p+f+'summary.csv')}
def costs(r,t):
    return float(r['old'+t+'_restricted_mean'])/float(r['new'+t+'_restricted_mean'])
def append_summary(label,r):
    cells(label,r['n'],count(r,'16'),ratio(r,'speed16'),count(r,'32'),ratio(r,'speed32'),ratio(r,'scale_old'),ratio(r,'scale_new'))
def summaries():
    header('数据及组别','文件','16 线程完成','16 线程加速','32 线程完成','32 线程加速','旧版扩展','新版扩展')
def main():
    allrows=records('')
    aux=[(d,'test',n) for d,n in names.items()]
    aux.extend([('LS','test_active','LSBench 有相关更新'),('LS','test_empty','LSBench 空流'),('OK','normalized_test','Orkut-R 合并重边')])
    put('# 各组实测结果')
    put()
    put('旧版为 0bbce27，新版为 bd38f98。完成数箭头从旧到新。加速比取相同线程数下旧版与新版的配对总时间之比，扩展比取同一版本 16 与 32 线程配对总时间之比，均以大于 1 为改善。括号内为配对文件数，分母为零时不报速度。每个文件取第一轮，增量调用限时 6 秒。')
    put()
    put('## 不同查询规模')
    put()
    put('留出集只取排名 10–99 的简单连通查询。Orkut-R 是反转已验证删除流的派生测试。')
    summaries()
    for d,n in names.items():
        for size in ('6','7','8','9','10','all'):
            r=allrows[d,'test',size]
            append_summary(('**'+n+' 合计**') if size=='all' else n+' '+size+'v',r)
    put()
    put('## 结构、空流与开发集影响')
    put()
    put('新同构类只取首次出现在留出集的带标签图形，每类一个文件。全部简单图包含开发集。空流表示完整更新中没有相关边，仍需验证输入。')
    summaries()
    for d,n in names.items():
        for g,label in [('simple','全部简单图'),('novel','新同构类')]:
            if (d,g,'all') in allrows:append_summary(n+' '+label,allrows[d,g,'all'])
    for d,g,n in aux[4:]:
        if (d,g,'all') in allrows: append_summary(n,allrows[d,g,'all'])
    put()
    put('## 共同完成的时间及输入吞吐')
    put()
    put('配对算术平均耗时以毫秒计。吞吐用配对文件的全部输入更新总数除以配对总秒数，以百万条每秒计。空流的高吞吐只衡量输入判定。仅旧、仅新、均超时均为文件数。')
    header('数据','线程','配对','仅旧','仅新','均超时','新版胜','均值 ms','百万条/秒','中位加速','几何平均')
    for d,g,n in aux:
        if (d,g,'all') not in allrows:continue
        r=allrows[d,g,'all']
        for t in ['16','32']:
            h='speed'+t+'_'
            def pair(s):
                return both(r.get(h+'old'+t+'_'+s),r.get(h+'new'+t+'_'+s))
            cells(n,t,*[r[h+k] for k in ('pairs','a_only','b_only','neither')],r.get(h+'wins') or '—',pair('mean'),pair('Mupdates_s'),factor(r.get(h+'median')),factor(r.get(h+'geomean')))
    put()
    put('## 查询组成的敏感程度')
    put()
    put('以查询规模分层，按带标签同构类整组重采样 2,000 次。区间是重采样分布的 2.5% 到 97.5% 分位数。它反映本批查询的组成差异，不包含对机器状态的重复采样。截断比将超时记为 6 秒，纳入全部文件。')
    ci={(x['ds'],x['group'],x['contrast'],x['metric']):x for x in read(p+'intervals.csv')}
    header('数据','同构类','线程','加速及区间','截断均值 ms','截断比及区间','新版扩展及区间')
    for d,g,n in aux[:-1]:
        if (d,g,'all') not in allrows: continue
        r=allrows[d,g,'all']
        def band(c,m='paired_ratio'):
            x=ci.get((d,g,c,m))
            if not x:return '—'
            return factor(x['point'])+' ['+number(x['p025'])+', '+number(x['p975'])+']'
        for t in ['16','32']:
            h='speed'+t
            x=ci[d,g,h,'restricted_ratio']
            assert abs(float(x['point'])-costs(r,t))<0.0001
            cells(n,x['classes'],t,band(h),both(r['old'+t+'_restricted_mean'],r['new'+t+'_restricted_mean']),band(h,'restricted_ratio'),band('scale_new') if t=='32' else '—')
    put()
    put('## 阶段时间')
    put()
    put('为避免随线程数变换样本，只取四个配置都完成的交集。单位为平均毫秒。写入区间与搜索可重叠，不能直接相加。未覆盖写入是流水线结束前仍需额外等待的部分。内部初始化未包含调用前的图载入和 Graphflow 预处理。')
    header('数据','交集','线程','增量总耗时','初始化','搜索','写入区间','未覆盖写入','结果归并')
    for d,g,n in aux:
        if (d,g,'all') not in allrows:continue
        r=allrows[d,g,'all']
        for t in ['16','32']:
            def stage(m):
                return both(r.get('common_old'+t+'_'+m),r.get('common_new'+t+'_'+m),3)
            cells(n,r['common'],t,*map(stage,['ms','init','search','span_ms','write','tail']))
    if Path(p+'repeat_summary.csv').exists():
        put()
        put('## 三轮及长限时复核')
        put()
        put('三轮组取排名 10–29，包含第一轮，要求一个配置三次全部返回后才使用其算术平均值。长限时组用排名 10、11 的文件。为避免换样本造成误判，下表同时列出相同文件在第一轮的结果。')
        datasets=[]
        for out,hi,title in [('repeat_',30,'三轮'),('long_',12,'60 秒')]:
            if not Path(p+out+'summary.csv').exists():continue
            short=list(collapse((r for r in read(p+'trials.csv') if 10<=int(r['rank'])<hi),range(1),6))
            datasets.append((title,{(r['ds'],r['group'],str(r['size'])):r for r in subsets(short)},records(out)))
        summaries()
        for title,a,b in datasets:
            for d,g,n in aux:
                k=d,g,'all'
                if k in a:
                    append_summary(n+' '+title+'组首轮',a[k])
                    append_summary(n+' '+title,b[k])
    if Path(p+'scale_summary.csv').exists():
        put()
        put('## LiveJournal 独立扩展实验')
        put()
        put('每档 10 个输入，限时 60 秒，单次只运行一个测试进程。取 6–10 个顶点各两个文件。共同样本列只含所有档位均完成的文件。最后两列仅要求对应两档均完成。')
        header('线程','完成','共同样本','共同均值 ms','共同加速比','相对 1 线程','相对 16 线程')
        for r in read(p+'scale_summary.csv'):
            cells(r['t'],r['finished'],r['common'],number(r['common_mean']),factor(r['common_speed']),ratio(r,'vs1'),ratio(r,'vs16'))
    Path(p+'TABLES.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    main()
