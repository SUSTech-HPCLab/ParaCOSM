# ParaCOSM 实验索引

当前实现从 [InterExecutor::SafeUpdates](../ParaCOSM/CSM/core/inter_executor/safe_updates.cpp) 进入。[开发指南](../ParaCOSM/CSM/README.md) 包含构建、示例和回归测试，[模块说明](../ParaCOSM/CSM/core/inter_executor/README.md) 说明查询规划、线程调度与提交顺序。

## 跨数据集实验

| 研究问题 | 报告 | 复现 |
| --- | --- | --- |
| 内存受限时如何分块计算带环商图 | [四图扩展性、超时与消元代价](safe-update-blocks/README.md) | [实验步骤](safe-update-blocks/REPRODUCE.md) |
| 自适应森林分区和搜索预算能否缓解长尾 | [四图 16 和 32 线程测试](safe-update-budget/README.md) | [实验步骤](safe-update-budget/REPRODUCE.md) |
| LSBench 带环商图、分区并行和 NewSP、CaLiG 的表现 | [四种 Safe Update 算法](safe-update-rings/README.md) | [复现实验](safe-update-rings/REPRODUCE.md) |
| 怎样统一估算 DCS 和搜索拆分的代价 | [运行时代价模型与搜索分解](safe-update-cost/README.md) | [实验步骤](safe-update-cost/REPRODUCE.md) |
| 何时值得构建 DCS，怎样缩短搜索尾部 | [运行时选择与负载均衡](safe-update-balance/README.md) | [实验步骤](safe-update-balance/REPRODUCE.md) |
| Safe Update 如何支持 TurboFlux 和 SymBi | [索引、计数与扩展性](safe-update-index/README.md) | [复现步骤](safe-update-index/REPRODUCE.md) |
| 运行时如何选择搜索内核 | [自适应策略](safe-update-adaptive/README.md) · [按查询规模统计](safe-update-adaptive/TABLES.md) · [回退分析](safe-update-adaptive/FOLLOWUP.md) | [实验步骤](safe-update-adaptive/REPRODUCE.md) |
| 不同图和查询规模上的基线表现 | [跨数据集对照](safe-update-cross/README.md) | [实验步骤](safe-update-cross/REPRODUCE.md) |

这些实验覆盖 Amazon、LiveJournal、LSBench 和 Orkut-R。每份报告对应当时的提交、机器、输入与超时设置。部分脚本用 Git 历史版本生成对照代码，复现前请保留相关提交以及各目录之间的相对路径。历史结果不能直接当作当前工作树的实测数据。

## Amazon 专项实验

| 主题 | 记录 |
| --- | --- |
| 高代价更新内部的搜索树拆分 | [单层拆分](safe-update-amazon/README.md) · [递归工作窃取](safe-update-recursive/README.md) |
| 跨插槽调度和邻接数据 | [NUMA 调度](safe-update-numa/README.md) · [只读局部性](safe-update-locality/README.md) |
| 搜索尾部负载和初始化 | [索引复制与尾部调度](safe-update-tail/README.md) · [索引构建融合](safe-update-fusion/README.md) |
| 分区回放和同步 | [快照复用与搜索收尾](safe-update-sharing/README.md) |

原始数据、绘图脚本和复现命令随报告保存。新的实验建议单独建目录，注明基线提交、输入、线程绑定、超时和正确性检查方式。把本地构建、临时图缓存和运行日志放在独立的工作目录。
