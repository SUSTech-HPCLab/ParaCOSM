# 复现实验

在能访问原始数据的 Linux 工作站上运行。需要完整 Git 历史、Bash、CMake、GNU Make、g++-12、Python 3.10 及以上、项目所需的 oneTBB 和 Taskflow、GNU time、patch、taskset 和 sha256sum。Python 分析只用标准库。不要在源目录运行耗时试验。

## 机器和数据

实测环境为 Ubuntu 24.04.4，GCC 12.4.0，Intel Xeon Platinum 8160，8 个插槽，每插槽 24 个物理核、48 个逻辑 CPU。[拓扑](cpu.txt)与原论文的 Xeon 8380 不同。四条并发测试通道分别从 NUMA 0、2、4、6 开始。每插槽选前 16 个物理核的一个硬件线程，16 线程用单插槽，32 线程用相邻两插槽各 16 核。实测 CPU 编号满足 `48 * node + 2 * j`，j 为 0 至 15。不同机器先核对 `lscpu -p=CPU,CORE,SOCKET,NODE`，并相应修改启动器和诊断脚本。Taskflow 保留相同进程 CPU 掩码，避免给新建线程池继承单核掩码。配对试验在同一通道运行，不并发运行同一对版本。试验时还有使用预留核的编译或检查任务，未隔离共享内存带宽或固定频率。

DATASETS_ROOT 下需要 amazon/AZ、livejournal/LJ、lsbench/lsbench_x1、orkut。具体文件与摘要见 [inputs.sha256](inputs.sha256) 和 [catalog.csv](catalog.csv)。核验阶段不下载数据。setup 用旧版 Graph::LoadFromFile 和 LoadUpdateStream 解析一次，保存顶点标签、排序邻接、每行向量容量和完整更新序列。缓存只用于本机、相同原生整数格式的可信输入。每个子进程重新构建一份可修改的图。输入解析、查询加载和 Graphflow 的 Preprocessing 在计时外。从构造 InterExecutor 到 SafeUpdates 返回都在计时内。进程墙钟另记 wall。用 [audit.csv](audit.csv) 核对边数、有效顶点、标签和重复更新。

## 命令

从仓库根目录运行。WORK 只在 setup 时要求为空。相同阶段可复用已写入的完整 JSON，启动器会检查二进制和查询摘要、更新数与超时配置。若要做独立新一轮，请新建 WORK。

```bash
export DATASETS_ROOT=/path/to/datasets
export WORK=/path/to/new-scratch-directory
script=docs/safe-update-cross/run.sh
bash "$script" setup
bash "$script" pilot
bash "$script" modes
bash "$script" held
bash "$script" repeat
bash "$script" long
bash "$script" scale
bash "$script" analyze
```

* pilot 跑索引 0–9，held 跑 10–99，两者是完整插入流。各组先按散列排序，[classes.py](classes.py) 只用于标注同构关系，不减少实际执行数。screen.py 给每个子进程的增量匹配设置 SIGALRM。若进程未进入匹配区间、异常退出或超过外部看门狗，单独记错。validate.py 对每个完成的执行核对已消费更新数、已应用更新数、结果变化次数、正负匹配数和最终边数。最终边数是原图边数加已应用更新数。
* repeat 在 held 的首轮基础上补两轮。long 延长限时，scale 单通道独占，避免与上述四通道并发。请先运行 held 导出单轮 trials.csv，再运行 repeat。analyze 只读导出的 CSV，可在没有数据集的机器上独立执行。
* 验证可另运行 `bash "$script" checks`，包含独立枚举、图写回、逐更新摘要、带标签 batch3 回归和单翻译单元 ASan/UBSan。check_projection.py 在提交 bd38f98 中，check_batch_labels.py 在 847a5d2 中。历史模式数据来自修复前的基线。控制组用 `bash "$script" controls`，需要额外编译探索分支。脚本先核对重建的各版本源码 SHA-256。[binaries.sha256](binaries.sha256) 记录实际执行文件，重新编译时调试路径及构建 ID 可能变化。
* [模式对照说明](MODES.md)记录了原始入口的差异。命令行也可直接用 `build/bin/csm -a parallel_graphflow -m safe_parallel -t 32 -d data.graph -u insertion.graph -q Q_FILE --auto-tuning 0 --report-initial 0 --print-prep 0`。Orkut-R 要先按 pack.cpp 反转已验证的删除序列，不能将原删除文件直接传入插入引擎。

## 列与分母

输入长度 input 为实际消费流长度。limit 为 0 代表全流，cap 是按秒计的匹配限时。applied 是通过分类且需要实际更新的边数，changed 是有非零结果的更新数，pos/neg 为累计正负匹配。计时毫秒列 ms、init、search、write、tail 分别是增量匹配、引擎内部初始化、搜索、未被搜索覆盖的写入、最后的结果归并。span_ms 记录写入开始到最后一个写线程结束的时间，与搜索有重叠。pipeline 包含 search 与 write。ms 还包含输入校验、内存释放等，不能把阶段相加后当作完整耗时。空路径可以在验证更新类型后直接返回，阶段时钟为零，ms 仍包含实际付出的工作。

汇总表中 speed16 和 speed32 指同线程基线与候选之比，scale_old 和 scale_new 指同一版本 16 与 32 线程之比。pairs 为双边完成数，a_only、b_only 分别只有分子配置、分母配置完成，wins 表示分母配置更快。ratio 为配对总用时之比，median 和 geomean 按文件计算。Mupdates_s 以输入流长度计，不等于每秒物理写边数。common 列只使用四个配置都完成的交集。restricted_mean 以相同限时截断所有观测，只用于限时内的服务成本比较。test_active/test_empty 分别使用独立算出的正数和零条相关更新。eligibility.py 按无序端点标签对及边标签统计原始更新流，再与查询的不同标签三元组求交。四条流已验证无重复、无已存在的边，故这个数应等于正常返回时的 applied。unknown_applied 是没有一次成功返回可查验的文件数。独立分类只用于分组，不填补匹配结果与时间。

analyze 在同一目录重算数据校验、汇总、区间、回退列表、表格及网页。若仅重算已发布的结果，从仓库根目录依次执行以下命令。

```bash
export WORK="$PWD/docs/safe-update-cross"
bash docs/safe-update-cross/run.sh analyze
```

若已安装 Node.js，还可运行 `python3 check-view.py Cross.html` 检查页面筛选与数据处理。该命令在 Node.js 中用模拟控件执行 HTML 的内嵌脚本，并与同目录的 summary.csv 比较。已发布数据包含 264 个可直接筛选的分组与线程组合，覆盖总时间、配对数、完成数和扩展比。页面没有单独的非简单图留出集选项，该项只见 CSV。附加对照与命令见 [SECONDARY.md](SECONDARY.md)。

[初始化诊断](LAYOUT.md)与无插桩补测分别使用 layout 和 confirm 阶段。运行 analyze 后，extensions.py 会将补测与主表分开输出。uncertainty.py 在每个数据集内部按查询规模分层，在各层以带标签同构类为单位有放回抽样，每次抽中一类保留其中所有文件。重复 2,000 次，记录第 2.5 和第 97.5 百分位。共同完成时间比、截断时间比、完成率百分点差分别重算。若抽样缺少可配对文件，仅该次时间比留空。重采样描述查询组成的敏感程度，无法估计单次运行的硬件噪声。

在留出集上筛查失去完成记录或耗时同时增加 20% 以上且超过 10 毫秒的文件。regressions.py 同时检查两档线程的版本差和新版自身的线程扩展。重新测量原始清单时先执行 analyze，再运行 adverse 和 analyze。adverse.py 读取当前 regressions.csv，若用自己的计时重算，所选文件可能不同。用仓库中已发布的 regressions.csv 可固定本轮选集。

Amazon 补充计划选择实验使用 planner 和 extra 阶段，先完成 setup。planner 在开发集上执行，extra 在全部排名 10–29 的 Amazon 文件上补测。两者与首轮比较相互独立。探索性复测的结果仅用于评估稳健性。

[回退复核](FOLLOWUP.md)的完整次序如下。先完成主表的 setup、pilot 和 held。secondary 和 planner 会编译额外的实现，各执行一次即可。flags 依次生成 lsflags.csv、azflags.csv 和 lslong.csv。steps 使用 controls 中的源文件补丁重建中间实现，输出 lssteps.csv。若已有这些文件，重算时应该一并保留与之匹配的 regressions.csv。

```bash
for stage in secondary later planner extra analyze adverse flags steps analyze
do
    bash "$script" "$stage" || break
done
```
