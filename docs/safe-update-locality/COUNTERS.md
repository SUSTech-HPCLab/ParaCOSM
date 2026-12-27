# 搜索访存诊断

## 当前结果

Xeon Platinum 8160 上的 Linux 6.8.0-151-generic 配置为 `perf_event_paranoid=4`。本次会话的核心事件和内存控制器事件均被拒绝。没有调整系统设置，也没有获得可报告的 PMU 数据。[核心事件申请](pmu/core.check) · [内存控制器事件申请](pmu/imc.check)

[页归属数据](samples.csv) 来自独立编译的诊断程序，按查询和线程数区分。该数据只能回答请求的地址属于哪个节点，以及访问代码被执行的频率。缓存、自适应页迁移和预取都会改变实际访存。不要将软件样本解释为硬件计数。

## 硬件采集入口

[run-amazon.sh](run-amazon.sh) 在实验目录中生成源代码和构建目录。以下命令适用于同一 CPU 型号、逻辑核编号和已授权的 perf 环境。在其输出目录内执行。

```bash
cd new-src
python3 pmu.py
./compile pmu_base pmu_safe_updates
./measure-pmu
python3 pmu_summary.py
```

脚本使用 Linux perf 的命名事件，显式指定六个 IMC。两个版本分别执行三张重点图，每档三轮，使用 0 和 1 号节点的固定核心。处理器核心事件和内存控制器事件分开运行。若申请失败会保存检查输出并以非零状态退出。具体文件命名见 [measure-pmu](measure-pmu)。

[汇总脚本](pmu_summary.py) 读取 perf 的分号分隔输出，分别生成 core_summary.csv 和 imc_summary.csv，每类应有 36 行数据。保留独立窗口和最小事件运行比例，检查是否发生事件复用。只接受本机 IMC 的 MiB 或无单位原始 CAS。迁移机器后需先确认 sysfs 单位。已用构造输入测试换算和缺失事件检查，尚无本机真实事件输出可以验证格式。

程序从禁用状态开始。诊断二进制文件通过 perf 的控制 FIFO 在进入搜索并行区前启用事件，退出并行区后立即停用。等待控制应答主要发生在日志中的 `team_ms` 之外。窗口包括重叠写回、辅助任务和退出并行区的同步，排除加载、准备和最终串行提交。该窗口与主表中最后一个搜索线程完成时的 `search` 有区别。这里的二进制文件不参与性能主表。

| 事件 | 解读 |
|---|---|
| `mem_load_retired.l3_miss:u` | 用户态退休加载指令中的 L3 未命中数。没有包含所有预取与写入 |
| `mem_load_l3_miss_retired.local_dram:u` | L3 未命中后由本地 DRAM 提供数据的退休加载 |
| `mem_load_l3_miss_retired.remote_dram:u` | L3 未命中后由远程 DRAM 提供数据的退休加载 |
| `uncore_imc_0` 到 `uncore_imc_5` 的 `cas_count_read` 和 `cas_count_write` | 选定插槽所有内存控制器的读写量，包含同插槽其他进程 |

远程 DRAM 比例可由 remote / (local + remote) 计算，分母不含其他数据来源。带宽分别汇总读取和写入，使用日志输出的窗口时长。若 perf 已按 sysfs 换算成 MiB，则 GiB/s 为 MiB × 1000 / (1024 × team_ms)。若确实输出原始 CAS 次数，则每次为 64 字节，不能二次换算。检查每个事件的单位、计数时间占比、是否出现 unsupported 或 not counted。IMC 必须使用空闲插槽单独测量，不能将插槽总量直接归给一个进程。32 线程用 CPU 0 和 48 作为两个插槽的 uncore 代表核，16 线程只用 CPU 0。跨插槽缓存命中、UPI 流量和远程 DRAM 次数是不同指标。

## 页采样复现

进入上述 new-src 目录，运行以下命令。交错放置的实验源代码从上版源码和 [make_layouts.py](make_layouts.py) 生成。采样只查询本进程页面，系统调用的目标节点指针为空。

```bash
python3 make_layouts.py
python3 diag.py base view round safe_updates
./compile sample_base sample_view sample_round sample_safe_updates
./diags base view round safe_updates
python3 samples.py --final
```

- 每个线程用单独的伪随机序列抽取约 1/32 的范围查询，单独对掩码检查取样。所有采样均在初始化后进行，任务窃取会改变线程分配和样本数。
- `offsets_total` 表示采到的范围查询次数，`targets_total` 表示其中非空的范围数。`mask_total` 为标签掩码读取样本数。`remote` 和 `unknown` 后缀分别表示远端页和未知页。比率计算排除未知页。
- `node0` 和 `node1` 为数组所在的基本页数。各数组的首尾页可能与其他分配共享。`entries` 为所有抽样区间的长度之和，`short` 为长度不超过 2 的区间数，`low` 是顶点编号小于 100000 的区间数，`cross` 是一对连续 32 位偏移跨越 64 字节边界的样本数。分类只用于离线描述，不参与执行决策。

本次另用 perf 的空事件模式验证控制接口。空事件测试不采集硬件计数。

## CPU 时间采样

[CPU 采样表](cpu_samples.csv) 汇总第一轮候选版本的六次 Linux SIGPROF 抽样。诊断程序只在搜索并行区设置 ITIMER_PROF，以 1 ms 的 CPU 时间为请求间隔，按信号送达时的指令位置归类。信号会合并，可能由不同线程接收，编译器内联也会影响函数归属。列值是样本数，不能用作周期、停顿或缓存未命中次数。未能由主程序符号解析的地址单列为 ??。
