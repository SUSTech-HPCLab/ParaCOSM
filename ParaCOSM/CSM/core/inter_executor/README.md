# InterExecutor

[命令行入口](../../matching_executor/main.cpp) 根据 `-m` 选择更新方式。[InterExecutor](inter_executor.h) 持有数据图引用和匹配器指针。[inter_executor.cpp](inter_executor.cpp) 实现普通批处理、队列等模式，[safe_updates.cpp](safe_updates.cpp) 实现 Safe Update 的入口。单次匹配内部的通用并行内核见 [InnerExecutor](../inner_executor/README.md)。

## 选择运行模式

Safe Update 使用 `-a parallel_graphflow`，要求固定顶点、仅插入边、正线程数和 3–32 个顶点的连通查询。匹配要求单射，不支持打印每个匹配。并行路径还要求插入流无自环。见[可运行的三角形示例](../../README.md)。

| 参数 | 执行方式 |
| --- | --- |
| `safe_parallel` | OpenMP 并行处理多个更新，每个搜索只看到该更新之前的有效插入 |
| `safe_omp`、`safe_tf` | 分别用 OpenMP、Taskflow 做分类和搜索，调用者按输入顺序应用更新 |
| `safe_omp_outer`、`safe_tf_outer` | 保留分类，使用匹配器默认的单次更新搜索 |
| `safe_omp_rescan`、`safe_tf_rescan` | 重新扫描最多 160 条的窗口，用于对照分类成本 |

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
