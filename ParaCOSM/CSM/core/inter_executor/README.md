# InterExecutor

[命令行入口](../../matching_executor/main.cpp) 根据 `-m` 选择更新方式。[InterExecutor](inter_executor.h) 持有数据图引用和匹配器指针。[inter_executor.cpp](inter_executor.cpp) 实现普通批处理、队列等模式，[safe_updates.cpp](safe_updates.cpp) 实现 Safe Update 的入口。单次匹配内部的通用并行内核见 [InnerExecutor](../inner_executor/README.md)。

## 选择运行模式

`safe_parallel` 支持 `parallel_graphflow`、`parallel_turboflux`、`parallel_symbi`、`parallel_newsp` 和 `parallel_calig`。其余 Safe Update 模式使用 `parallel_graphflow`。要求固定顶点、仅插入边、正线程数和 3–32 个顶点的连通查询。匹配要求单射，不支持打印每个匹配。并行路径还要求插入流无自环。见[可运行的三角形示例](../../README.md)。

| 参数 | 执行方式 |
| --- | --- |
| `safe_parallel` | OpenMP 并行处理多个更新，每个搜索只看到该更新之前的有效插入 |
| `safe_omp`、`safe_tf` | 分别用 OpenMP、Taskflow 做分类和搜索，调用者按输入顺序应用更新 |
| `safe_omp_outer`、`safe_tf_outer` | 保留分类，使用匹配器默认的单次更新搜索 |
| `safe_omp_rescan`、`safe_tf_rescan` | 重新扫描最多 160 条的窗口，用于对照分类成本 |

### 索引和可见性

[IndexedMatching](../../matching_executor/indexed_matching.h) 按两端顶点标签和边标签建立有向查询边表。TurboFlux 和 SymBi 的普通模式沿用可变 DCS 和逐次传播。`safe_parallel --report-initial 0` 只准备查询计划，进入增量阶段后再并行建立[候选索引](safe_update/candidates.hpp)。指定初始匹配时，TurboFlux 和 SymBi 还会构造普通索引，NewSP 和 CaLiG 使用 GraphFlow 单独计算初始图。

TurboFlux 只沿查询生成树传播，SymBi 沿整个查询 DAG 传播。两者在初始图与所有有效插入的并集上，依次检查父节点和子节点的支持关系。任何前缀中的合法映射都能提供这些支持，因此索引只能用于剪枝。每次搜索仍通过本地回放头检查所有实际边及其标签。没有边版本号。只支持整段已知的插入流。完成后保留查询相关的图更新，不维护可供其他模式接续的动态 DCS。

TurboFlux 和 SymBi 的候选列默认每个顶点占一个字节。可在命令前指定 `PCSM_SAFE_DCS=bits`，将每个角色的候选列按 64 个顶点打包，并跳过被标签或必要边类型排除的顶点。用 `PCSM_SAFE_DCS=byte` 恢复默认。GraphFlow 不构建这些候选列。输出中的 `columns` 和 `dcs_ms` 分别表示布局和构建时间，见[完整实验和补充样本](../../../../docs/safe-update-index/README.md)。

NewSP 与 CaLiG 的 [Safe Update 适配器](safe_update/neighborhood.hpp)默认使用 `cost`。NewSP 按邻居标签与边标签检查数量。CaLiG 进一步在每组内找互不相同的邻居来支持各个查询角色。对于这两个适配器，`byte` 强制扫描邻居，`bits` 可从已有分组和频次掩码取得数量。两者均复用前缀搜索，未调用独立 NewSP 程序或维护可变 CaLiG 索引。

### 自适应筛选与回放

设置 `PCSM_SAFE_DCS=auto` 后，[运行时策略](safe_update/policy.hpp)根据去重后的更新量、图的大小、边类型数和查询结构决定是否构建可选候选列。`Index` 行的 `shape` 标明匹配器的传播结构，`columns=auto` 对应的 `strategy=bits` 表示实际构建了对应的紧凑筛选器，`strategy=skip` 表示跳过。单顶点标签的类型化搜索仍会细化候选域。GraphFlow 没有这个 DCS 构建步骤，显式指定 `auto` 时也能启用共享搜索优化。

* 高度倾斜的投影图使用更小的任务块。在分区内提早认领部分高代价更新，回放头按需要前进或回退。取消时按原始位置提交连续前缀。
* [树形查询](safe_update/forest.hpp)把相同标签引起的单射冲突纳入分支依赖。只有所有边和冲突都分开的子问题才能相乘。[两跳路径计数](safe_update/arms.hpp)将中间点排除原路返回后的贡献累加到父顶点。
* 单环查询在确定主备搜索顺序后分别识别双向连接路径。有长分支时，利用插入前两端可见的邻居交集维护三角形数量。使用终端统计时，若前缀中有一个同标签顶点，需扣掉占用该点的所有延伸。多重冲突继续逐个搜索。
* [类型化交集](safe_update/intersections.hpp)为小候选域的部分行建立公共邻居计数。每个线程从分区边界恢复计数，再根据本线程的回放增减。带一个独立叶子的[终端连接](safe_update/terminal.inl)可以用度数加权，消除相同数据顶点被重复使用的项。超过空间或计算预算就回到普通搜索。
* `lag_ms` 是有任务线程结束自身更新队列的最晚和最早时刻之差。`mean_lag_ms` 是这些线程相对最晚时刻的平均差。提前结束的线程仍可协助搜索和写图。两者均不能直接视作空闲时间。

在 `safe_parallel` 中，商图、分隔集和[投影增量连接](safe_update/messages.inl)在单次更新与汇总阶段都使用无符号 128 位计数。汇总加法检查溢出。CLI、批处理 CSV、跟踪文件和基准程序的 `pos` 输出完整十进制数。原有 `size_t` 接口在上界饱和，完整值通过 `PositiveResultsWide()` 或 `PositiveResultsText()` 读取。显式指定的结果限制仍按更新生效。普通锚边搜索的单次计数器仍为原生宽度。

`Accounting` 中的 `wide_updates` 表示超过原生宽度的单次更新数，`at_cap` 表示到达配置上限的次数。`wraps` 为兼容旧记录而保留，成功返回时为零。对于[过去的 64 位结果](../../../../docs/safe-update-balance/README.md)，只有在单次更新均未触顶时，才可用 `wraps * 2^64 + pos` 恢复总数。

### 按代价选择搜索策略

使用 `PCSM_SAFE_DCS=cost` 开启[运行时代价模型](safe_update/cost.hpp)。TurboFlux 和 SymBi 默认用 `byte`，NewSP 和 CaLiG 默认用 `cost`。模型最多抽取 512 条去重后的相关更新，从匹配的锚边向后看两层，用候选访问量估算筛选收益和列构建成本。搜索时用已经展开的兄弟分支的平均工作更新估计，结合剩余宽度、递归深度和空闲线程数决定是否[拆分](safe_update/steal.inl)以及每次领取多少候选。原有同插槽共享和跨插槽整块调度继续生效。

* 四个适配器共享[有预算的顺序选择](safe_update/trial.hpp)。有两个顺序的分组 DFS 在同一锚边和前缀比较最多 64 对工作量。预算耗尽时恢复计数、清空顺序缓存，再试另一个顺序。两个顺序都超出预算时完整重跑一次。试跑不向空闲线程派发分支，只有成功的搜索才能计数。没有备选顺序时直接执行原计划。
* [森林分区](safe_update/quotient_cost.inl)按每个容斥项估算回放工作量、恢复列和合并结果的代价。增加分区节省的工作量不足时保留较少的分区。不同绑定和容斥项仍然可以并行。只有顶点标签的树查询也能在预计搜索代价较大时使用[按标签对分组的商图](safe_update/quotient_view.inl)。
* 对稠密、按顶点标签分组的查询，[局部位集](safe_update/window.inl)只在固定回放前缀内有效。每个剩余角色最多 64 个候选，相邻角色检查可见边，同标签角色排除重用。超宽或耗尽计算预算时丢弃整个局部结果，交回原搜索路径。
* 对单顶点标签、多个边标签的图，先完成必要的候选域筛选。如果存在小的独立分隔集，可枚举它的单射绑定。[中心与分支](safe_update/separator.hpp)增量维护邻居交集和叶子权重。[商图计算](safe_update/quotient.hpp)也允许空分隔集。森林部分按后序将变化向根传播，[带环部分](safe_update/core_plan.inl)按端点对维护路径权重或按候选元组维护尚未满足的约束。两条路径都用容斥消除非单射项，按更新计算差值后再应用结果上限。超过工作量、内存或算术界限均回退。取消时仅提交已完成的连续前缀，两条分解路径在完成归并前可放弃整批。
* 在高代价的类型化查询上，[分块规划](safe_update/block_plan.inl)在等式约束确定后识别不受更新影响的区域。[消元器](safe_update/blocked.inl)按当前可用空间和连接规模选顺序，跨项复用单边界静态权重。[三端点索引](safe_update/triple_plan.inl)只给出可能的键，初始位置表只包含初始图的边，增量乘积仍按当前前缀维护。超出支持范围时回退。见[四图实测和内存范围](../../../../docs/safe-update-blocks/README.md)。
* `Index` 的 `visits`、`peak`、`build`、`avoid`、`handoff` 是启发式估计。实际构建看 `strategy`，DFS 内成功的非空候选域位集求值次数看 `joins`，分解路径看 `algorithm=separator`、`algorithm=quotient` 或 `algorithm=cyclic_quotient`。分解任务按绑定、容斥项和连续前缀分区拆分，`jobs` 按每个任务负责的输出份额折算。此时 `lag_ms` 也包含最终归并等待。见[带环商图实验](../../../../docs/safe-update-rings/README.md)与[代价模型实验](../../../../docs/safe-update-cost/README.md)。

### 其他更新模式

`batch_all` 在固定顶点插入流上并行分类并按顺序执行匹配。包含其他类型更新时使用原有窗口路径。旧版在最终图上对所有更新枚举会重复计数，不能将历史速度与修复后的数字直接对照。

## 沿一次并行更新读代码

| 阶段 | 主要实现 | 需要保持的条件 |
| --- | --- | --- |
| 校验、规划和筛选 | [prepare.hpp](safe_update/prepare.hpp) · [plan.hpp](safe_update/plan.hpp) | 校验端点后再访问邻接。分片筛选保留流顺序 |
| 初始化 | [rows.hpp](safe_update/rows.hpp) · [delta.hpp](safe_update/delta.hpp) · [initialize.hpp](safe_update/initialize.hpp) | 重复边保留首次出现。全流角色掩码只用于排除候选 |
| 分区和回放 | [scheduler.hpp](safe_update/scheduler.hpp) · [replay.hpp](safe_update/replay.hpp) | 双向取任务共用一个原子计数。搜索第 j 条有效插入前恢复前 j 条的状态 |
| 并行搜索 | [pipeline.hpp](safe_update/pipeline.hpp) · [probe.hpp](safe_update/probe.hpp) · [trial.hpp](safe_update/trial.hpp) | 同一前缀上的两次试跑只计一次结果。更换搜索顺序时清空相关缓存 |
| 跨线程借用 | [domains.hpp](safe_update/domains.hpp) · [steal.inl](safe_update/steal.inl) | 借入的子树引用所有者的回放状态，所有借用者返回后才能推进 |
| 写图和收尾 | [writeback.hpp](safe_update/writeback.hpp) · [safe_updates.cpp](safe_updates.cpp) | 每行独占写入。取消后只提交连续完成的前缀，团队结束后发布元数据 |

[ordered.hpp](safe_update/ordered.hpp) 保存按顺序执行时使用的窗口和搜索器。私有实现仍通过一个 C++ 翻译单元编译，便于编译器内联热路径。各个 `.hpp` 可以独立包含。`.inl` 在 `Probe` 声明后载入，分别实现 [DFS](safe_update/dfs.inl)、[叶子计数](safe_update/leaf.inl)、[环连接](safe_update/cycle.inl)、[按边类型搜索](safe_update/typed.inl) 和工作窃取。

## 验证改动

从 `ParaCOSM/CSM` 运行 `make check`。修改调度或校准时，先看 [C++ 边界测试](../../tests/safe_update_invariants.cpp)。[Python 用例](../../scripts/) 通过实际 CLI 检查前缀计数、图写入和多线程行为。

- 设置 `PCSM_SAFE_TRACE` 为独立输出路径，逐行记录原始插入位置、累计正匹配数和负匹配数。不同进程需要不同路径。
- 设置 `PCSM_SAFE_VERIFY=1` 验证并行提交后的邻接、标签和边数。性能计时前请取消这两个环境变量，程序按变量是否存在判断。
- `search` 与实际写入区间可能重叠。`write` 表示暴露出来的写入时间，`span_ms` 表示写入起止之间的跨度。不要把它们重复计入总时间。

[实验索引](../../../../docs/README.md) 汇集跨图实验和早期 Amazon 专项报告。[早期批处理说明](INTER_EXECUTOR_README.md) 记录原始接口的演进。
