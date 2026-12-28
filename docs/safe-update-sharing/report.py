"""Build the Chinese report from measured medians and per-trial checks."""
from summarize import read, total, focus, win
from collections import defaultdict
from pathlib import Path
import statistics as st

xs = read('matched100')
groups = {(r['group'], r['stage']):r for r in read('matched_stages')}
replay = {(r['group'],r['metric'],int(r['threads'])):r for r in read('replay_summary')}
controls = read('control_medians')
rv = read('trace_hashes')
assert len(xs)==len(rv)==100 and len(controls)==16
assert all(r['old32']==r['new16']==r['new32'] for r in rv)
old = '94c2fcaca09e9eb82c3e0d7772fda48403149bf2'
new = 'fd42a6ab5724586bd14aaf1a488ed4841cec9676'
commit = 'https://github.com/SUSTech-HPCLab/ParaCOSM/commit/'
out = []
add = out.append
def pct(a,b):
    return f'{100*(a/b-1):+.2f}%'
def change(r,k):
    return pct(float(r[k]),float(r['repeat_'+k]))
def scale(r,k,p=''):
    return float(r[p+k+'16'])/float(r[p+k+'32'])
def pair(r,k):
    return f"{float(r['repeat_'+k]):.2f} → {float(r[k]):.2f}"
def title(head):
    add('| '+' | '.join(head)+' |')
    add('|:---|'+'---:|'*(len(head)-1))
def row(*args):
    add('| '+' | '.join(str(s) for s in args)+' |')
def scope(key):
    return groups['fixed100',key]
def metric(k,threads=32,g='fixed100'):
    return replay[g,k,threads]
def rates(r):
    return f"{float(r['baseline_ratio']):.3f}× → {float(r['new_ratio']):.3f}×"

a,b=scope('search'),scope('ms')
add(f"""# Safe Update 的分区快照复用与搜索收尾

[离线交互图](Amazon.html) · [100 图明细](matched100.csv) · [分组结果](matched_stages.csv) · [回放和收尾](replay_summary.csv) · [逐更新校验](trace_hashes.csv) · [复现实验](run-amazon.sh)

在同一台机器上复测[上版 {old[:7]}]({commit+old})与[新版 {new[:7]}]({commit+new})。固定 100 张查询图的 32 线程搜索总耗时变化 **{float(a['change32']):+.2f}%**，增量匹配变化 **{float(b['change32']):+.2f}%**。搜索 16→32 加速比为 {rates(a)}，增量匹配为 {rates(b)}。

新版 32 线程对比新版 16 线程，搜索在 {win(xs,'search32','search16')}/100 张图上更快，增量匹配在 {win(xs,'ms32','ms16')}/100 张图上更快。按同轮号配对，增量匹配赢 {sum(int(r['wins']) for r in xs)}/300 次。对比复测上版 32 线程，搜索在 {a['wins32']}/100 张图上更快，增量匹配在 {b['wins32']}/100 张图上更快。

三张重点图的 32 线程搜索合计变化 {float(groups['focus','search']['change32']):+.2f}%，其余 97 张合计变化 {float(groups['other','search']['change32']):+.2f}%。32 线程回放次数变化 {float(metric('advances')['pct']):+.2f}%，分段计时外耗时从 {float(metric('outside')['baseline']):.2f} ms 变为 {float(metric('outside')['new']):.2f} ms。后者包含启动和释放等多项成本。评估搜索本身应看搜索列，不能直接使用增量匹配的变化。

## 重点查询

单位为 ms。每张图每档线程各跑三次，取中位数。各表箭头从复测上版指向新版。
""")
title(['查询','16T 搜索','32T 搜索','32T 变化','搜索倍率','新版增量 16T → 32T'])
for p in focus:
    r=next(r for r in xs if r['path'][3:]==p)
    row(p,pair(r,'search16'),pair(r,'search32'),change(r,'search32'),
        f"{scale(r,'search','repeat_'):.3f}× → {scale(r,'search'):.3f}×",
        f"{float(r['ms16']):.2f} → {float(r['ms32']):.2f}")
add('\n三张重点图的搜索后耗时合计为 %.3f → %.3f ms。搜索越早完成，可与写图重叠的时间有时也越短。' %
    (float(metric('write',32,'focus')['baseline']),float(metric('write',32,'focus')['new'])))
add('\n## 100 图分阶段耗时\n')
title(['阶段','16T 合计','变化','32T 合计','变化','16→32'])
for name,k in [('初始化','init'),('搜索','search'),('写图跨度','span_ms'),('搜索后耗时','write'),('并行段','pipeline'),('增量匹配','ms'),('进程含加载（秒）','wall_s')]:
    r=scope(k)
    row(name,*[v for t in ['16','32'] for v in [f"{float(r['baseline'+t]):,.2f} → {float(r['new'+t]):,.2f}", f"{float(r['change'+t]):+.2f}%"]],rates(r))
add(f"""
除完整进程外均为 ms。增量匹配采用程序打印的 Incremental Matching，含准备与清理，不含图文件加载。写图可以与搜索重叠，不能将跨度直接加到搜索时间上。并行段从初始化结束计至线程汇合及统计结束。每一列独立取中位数。

表中倍率为逐图中位数的合计之比。增量匹配逐图倍率的几何均值为 {float(b['baseline_geo']):.3f}× → {float(b['new_geo']):.3f}×，有 {b['better_scale']}/100 张图的倍率提高。按相同口径，[上轮记录](../safe-update-fusion/README.md)的 32 线程搜索与增量匹配分别为 {float(a['history32']):.2f} ms 和 {float(b['history32']):.2f} ms。

## 回放与同步

每次前进或撤销一条插入都计入一次回放。载入次数包含清空首分区的工作副本。按每次运行的时间戳计算未重叠写图和收尾余量，再对每张图分别取中位数。[逐图数据](retirement.csv)
""")
title(['样本','指标','16T 合计','变化','32T 合计','变化'])
for g,desc in [('fixed100','固定 100 图'),('short28','短查询 28 图')]:
    for k,name in [('advances','回放次数'),('head_loads','载入次数'),('pending','未重叠写图 ms'),('drain','收尾余量 ms'),('write','搜索后合计 ms'),('outside','分段计时外 ms')]:
        vals=[]
        for t in (16,32):
            r=metric(k,t,g)
            n=0 if k in ['advances','head_loads'] else 3
            vals.extend([f"{float(r['baseline']):,.{n}f} → {float(r['new']):,.{n}f}",f"{float(r['pct']):+.2f}%"])
        row(desc,name,*vals)
add("""
未重叠写图取最后一次写图结束晚于搜索结束的部分。收尾余量从两者都结束起算，包含唤醒、清理、OpenMP 汇合和少量串行统计。它不能精确分离锁等待。搜索后合计为程序的 write 字段。

分段计时外的时间按每次 Incremental Matching 减去 init、pipeline 和 tail 计算。它包含输入校验、OpenMP 团队准备、输出和临时内存释放等工作，无法单凭差值判断其中某一项节省了多少。

## 查询分布

""")
title(['样本','张数','16T 搜索变化','32T 搜索变化','搜索倍率','32T 增量变化','增量倍率'])
for k,name in [('focus','重点查询'),('other','其余查询'),('short28','固定短查询'),('indexed','启用叶子索引'),('unindexed','未启用叶子索引')]:
    u,v=groups[k,'search'],groups[k,'ms']
    row(name,u['n'],f"{float(u['change16']):+.2f}%",f"{float(u['change32']):+.2f}%",rates(u),f"{float(v['change32']):+.2f}%",rates(v))
for desc,sign in [('减少',1),('增加',-1)]:
    changes=sorted([(float(r['search32'])-float(r['repeat_search32']),r['path'][3:]) for r in xs], reverse=sign==-1)
    add('\n32 线程搜索时间'+desc+'最多的查询中，前五项为'+'、'.join(f'{p}（{d:+.2f} ms）' for d,p in changes[:5] if sign*d<0)+'。')

prior = read('prior_layout')
prior_runs = defaultdict(list)
for r in read('prior_trials'):
    prior_runs[r['path'],r['threads']].append(r)
assert len(prior_runs) == 258 and all(len(v) == 3 for v in prior_runs.values())
assert {r['path'] for r in prior} == {r['path'] for r in xs}
for r in prior:
    actual = next(x for x in xs if x['path'] == r['path'])
    for t in ('16','32'):
        for k in ['ms','pipeline','init','search','span_ms','write']:
            values = [float(v[k]) for v in prior_runs[r['path'],t]]
            assert abs(st.median(values)-float(r[k+t])) < 1e-5
    assert all(actual[k]==r[k] for k in ['positive','negative','applied','unsafe'])
add("""
## 分区快照的存储

[中间版 35621b8](https://github.com/SUSTech-HPCLab/ParaCOSM/commit/35621b8e46e21e646abd38a76245b18c0d667cf9)已包含双向领取、搜索计数与收尾优化，各边界仍独立分配。它也跑完 774 次计时和 300 次图结构校验。[中间版汇总](prior_layout.csv) · [中间版逐次数据](prior_trials.csv)

最终版在一块连续内存中放置同样数量的分区快照。至少有四个边界且顶点数达到 262,144 时，向系统建议使用透明大页，并在按行填充之前并行按 2 MiB 步长首次写入。实际页大小由系统决定。小缓冲区跳过该并行步骤，保留常规按行填充。两版的写图代码和写图门槛相同。

以下比较两次独立测量的三轮中位数合计，单位为 ms。该对照没有交错运行，差异可能受系统负载影响。
""")
title(['阶段','中间 16T','最终 16T','变化','中间 32T','最终 32T','变化'])
for label,k in [('初始化','init'),('搜索','search'),('写图跨度','span_ms'),('搜索后耗时','write'),('增量匹配','ms')]:
    values=[]
    for t in ['16','32']:
        x,y=total(prior,k+t),total(xs,k+t)
        values.extend([f'{x:,.2f}',f'{y:,.2f}',pct(y,x)])
    row(label,*values)
values=[]
for t in ['16','32']:
    x = sum(st.median(float(v['ms'])-float(v['init'])-float(v['pipeline'])-float(v['tail'])
                      for v in prior_runs[r['path'],t]) for r in prior)
    y = float(metric('outside',int(t))['new'])
    values.extend([f'{x:,.2f}',f'{y:,.2f}',pct(y,x)])
row('分段计时外',*values)

add("""
## 实现与边界

1. 同一分区的线程共享初始化生成的只读链头快照。常规领取从入口向前，后到的线程可从出口向后领取连续块。队列用一次 64 位原子操作拿到两端已领取的块数，两者之和小于分区块数时领取才有效。两个方向不会领取同一块。
2. 使用带 NUMA 本地偏好的剩余量估计。估计值不超过半个分区且当前线程平均每次更新不超过 50 µs 时，可以从后端窃取。高代价更新保留正向领取。50 µs 是这台机器试跑后选择的经验值。方向不影响可见性。
3. 每个线程只在进入分区时复制较近的边界，随后前进或撤销到当前更新之前。反向撤销从插入边两端原有的前驱链头恢复。搜索树的借用者归还后才改动私有链头。共享范围是不可变的分区边界和链节点，区间内仍有重复回放，也仍需工作副本。没有给边加 Version ID。
4. 仍以 7/8 团队完成和所有块均已领取作为并发写图条件。晚到的工作线程直接尝试写图，写完时若全部搜索已结束就跳过重新加锁。仅唤醒有等待者的域。在尚无成功借用的域内，写完后已有四个空闲助手时，多余线程可以退出。提交仍按输入顺序取连续前缀，有缺口时重建前缀。
5. 同标签的两个叶子可以复用双亲邻居集合的大小与交集。仅在双亲都已绑定后仍有变化的排除项时启用，逐分支扣除已用顶点。该缓存属于单线程和一次冻结的更新。对于中间顶点不再被其他约束访问的两条边，先求子顶点度数之和，再减去不可用的中间顶点对应的度数和已知邻居。条件不满足时保留普通 DFS。没有按查询编号、文件名或图指纹走特定路径。

## 单项对照

在 8 张查询图上按轮换顺序交错执行四种构建，16 和 32 线程各三次，共 192 次。[逐次数据](control_trials.csv) · [中位数](control_medians.csv)

- old 是复测上版，new 是完整新版。
- fixed 保留新搜索与收尾，只还原为单端领取。上版已允许从最近边界恢复第一次访问，区别在后续块的领取与推进方向。
- separate 保留双端领取和新搜索，只还原旧的唤醒与写图入口。
""")
title(['线程','指标','上版','只还原领取','只还原收尾','新版'])
for t in ['16','32']:
    subset=[r for r in controls if r['threads']==t]
    assert len(subset)==8
    for k,name in [('advances','回放次数'), ('init','初始化 ms'), ('search','搜索 ms'), ('span_ms','写图跨度 ms'), ('write','搜索后耗时 ms'), ('ms','增量匹配 ms')]:
        row(t,name,*[f"{total(subset,e+'_'+k):,.{0 if k=='advances' else 3}f}" for e in ['old','fixed','separate','new']])

for t in ['16','32']:
    subset=[r for r in controls if r['threads']==t]
    def delta(ref,k):
        return pct(total(subset,'new_'+k),total(subset,ref+'_'+k))
    add(f"\n{t} 线程完整新版相对单端领取，回放次数变化 {delta('fixed','advances')}，搜索时间变化 {delta('fixed','search')}。相对旧收尾策略，搜索后耗时变化 {delta('separate','write')}。")
diag=read('diagnostics')
assert len(diag)==64
d=[x for x in diag if x['exe']=='diag_new']
assert total(d,'reverse_chunks')>0 and total(d,'exit_loads')>0
add(f"""
另用带计数的 32 线程构建做了 64 次诊断，不计入上表。新版 32 次诊断共从后端领取 {int(total(d,'reverse_chunks')):,} 块，使用出口快照 {int(total(d,'exit_loads')):,} 次。一次载入可处理多个块，正向领取有时也会选择出口快照。下表是各线程放下自身搜索任务的时间中位数与最后一个线程的差距，按每张图四次诊断取中位数。提前结束的线程仍可写图或帮忙搜索，差距不等于空闲时间。[逐线程数据](workers.csv) · [诊断](diagnostics.csv)
""")
title(['查询','上版差距 ms','新版差距 ms','新版反向块数合计','新版出口载入合计'])
for x in read('tails'):
    subset=[r for r in d if r['query']==x['query']]
    row(x['query'],f"{float(x['old_gap']):.3f}",f"{float(x['new_gap']):.3f}",
        int(total(subset,'reverse_chunks')),int(total(subset,'exit_loads')))

add(f"""
## 复现实验

[八路 Xeon Platinum 8160](cpu.txt)，GCC 12 Release，OpenMP safe_parallel。16 线程在一个插槽使用 16 个物理核，32 线程从相邻插槽再取 16 个物理核。四组实验使用互不重叠的插槽对。两版按同一顺序、同一绑核分别跑完三轮，按轮号交替 16 和 32 的先后顺序。关闭自动调优与初始匹配。整批测量的系统负载可能随时间变化，较小的差异需要谨慎解释。

一张 Amazon 数据图，初始 2,199,067 条边，244,341 条插入。固定的 100 张标签同构去重查询图含 71 张 8v、15 张 6v 和 14 张 7v。另测 29 个重复结构的文件以补齐 8v 全集。复测上版和最终版共 129 × 2 × 3 × 2 = 1,548 次正式计时，调参和诊断不计入。每次对比正负匹配、实际应用和 unsafe 数。[路径与绑核](catalog.csv) · [上版计时](baseline_trials.csv) · [新版计时](trials.csv) · [8v 全集](complete8v.csv)

固定样本另跑上版 32 线程和新版 16、32 线程，按字节核对 {int(total(rv,'applied')):,} 条逐更新参考记录，检查 300 次提交后的图结构。验证的是累计计数和图结构，未保存所有匹配映射。新增[穷举测试](../../ParaCOSM/CSM/scripts/check_replay.py)核对跨分区、重复插入、实际团队缩小、上限截断和叶子约束。另做 12 次人为缺口检查，逐条核对连续前缀和写入图。

在包含两版提交的仓库内，将环境变量 AZ 设为包含 data_graph、6v、7v、8v 的 Amazon 数据目录。在具备相同 CPU 编号的 Linux 主机上从本文目录运行 `bash run-amazon.sh`。需要 Python 3、GNU time、Make、CMake 和 g++-12。脚本会在新建目录中校验输入、编译、计时、校验轨迹并生成报表。实验按阶段执行，已核对源码归档、对照构建的生成过程和日志重算，未另行从头重跑整合脚本。

字段说明见[分析代码](baseline.py)。matched100.csv 中 repeat_ 表示本轮复测上版，old_ 表示上轮归档，新版字段无前缀。comparison.csv、stages.csv、rounds.csv 与 rollup.csv 中的旧值使用上轮归档。
""")
Path('RESULTS.md').write_text('\n'.join(out).rstrip()+'\n')
