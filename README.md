<!-- <img width="576" height="428" alt="image" src="https://github.com/user-attachments/assets/07a46021-d8af-405d-8c65-01644e7296f0" /> -->


<p align="center">
<img src="docs/img/ParaCOSM.svg" alt="paracosm" width="400" margin="10px"/>
</p>

<h2 align="center">
ParaCOSM: A Parallel Framework for Continuous Subgraph Matching
</h2>


Haibin Lai, Sicheng Zhou, Site Fan, Zhuozhao Li*


## *Abstract*

Continuous Subgraph Matching (CSM) has been widely studied, yet most single-threaded algorithms struggle with large query graphs. Existing CSM algorithms on CPU suffer from load imbalance in searching and sequential updates to the index structure.

In this paper, we present `ParaCOSM` (Parallel COntinuous Subgraph Matching), an efficient parallel framework for existing CSM algorithms on CPU. `ParaCOSM` leverages two levels of parallelism: inner-update parallelism and inter-update parallelism. Inner-update parallelism uses a fine-grain parallelism approach to decompose the search tree during each CSM query, enabling efficient search for large queries under load balancing. In inter-update parallelism, we introduce an innovative safe-update mechanism that uses multi-threading to verify the safety of multiple updates, thereby enhancing the overall throughput of the system under large-scale update scenarios.
`ParaCOSM` achieves 1.2 X to 30.2 speedups across datasets and up to two orders of magnitude faster execution, with up to 71% higher success rates on large query graphs.


## Latest News

- [2025/09] `ParaCOSM` won CCFSys2025 Graph Computing Challenge with `excellent` prize. 
- [2025/09] `ParaCOSM` announce path for developing plan 1.1 .
- [2025/09] `ParaCOSM` is presented in 54th International Conference on Parallel Processing (ICPP25)!
- [2025/08] We are excited to open source the alpha release of `ParaCOSM`!
- [2025/07] The main documents and analysis of CSM problem are summarized. 
- [2025/04] The main codes and structures for `ParaCOSM` are finished.
- [2025/04] `ParaCOSM` now support `CaLiG` and `NewSP` algorithms in a parallel version.
- [2025/03] `ParaCOSM` now support `Turboflux` and `Graphflow` algorithms in a parallel version.
- [2025/02] `ParaCOSM` now support `Symbi` algorithm in a parallel version.

## Quick Start

Build the C++20 command-line matcher with CMake 3.16+, OpenMP and oneTBB.
Taskflow headers are included. These commands start at the repository root.

```sh
cd ParaCOSM/CSM
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF
cmake --build build --target csm -j 8
./build/bin/csm --help
```

See the [build and test guide](ParaCOSM/CSM/README.md) for a runnable example.
For insertion streams with fixed vertices, use `-m safe_parallel --report-initial 0`
with `-a parallel_graphflow`, `parallel_turboflux`, `parallel_symbi`, `parallel_newsp` or `parallel_calig`.
See the [indexed Safe Update study](docs/safe-update-index/README.md) for
the tree and DAG filters and the limits of the comparisons.
Set `PCSM_SAFE_DCS=auto` to try [adaptive indexing and search scheduling](docs/safe-update-balance/README.md).
Set `PCSM_SAFE_DCS=cost` to try the [shared cost model for DCS and subtree splitting](docs/safe-update-cost/README.md)
with TurboFlux or SymBi. Both default to `byte`.
The [NewSP and CaLiG Safe Update adapters](docs/safe-update-rings/README.md)
default to `cost`. They use neighborhood cover and local injectivity filters,
respectively. All four share the same prefix executor and typed quotient joins.
With `cost`, all four also support [budgeted order trials and adaptive forest partitions](docs/safe-update-budget/README.md).
For expensive cyclic joins, see the [blocked elimination and 16/32-thread study](docs/safe-update-blocks/README.md).
The [Safe Update guide](ParaCOSM/CSM/core/inter_executor/README.md) describes
the ordered OpenMP and Taskflow modes, the parallel engine and their input limits.

### CUDA builds

The default configuration includes GPU modes and needs a CUDA Toolkit.
Use CMake 3.18 or later and a host compiler supported by your toolkit.
For example, from the repository root on a V100 system with CUDA 11.5:

```sh
cd ParaCOSM/CSM
cmake -S . -B build-v100 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=70 \
  -DCMAKE_CXX_COMPILER=/usr/bin/g++-10 -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-10
cmake --build build-v100 --target csm -j 8
./build-v100/bin/csm --help
```

Use architecture `80` for A100 or omit the architecture option for the default
`70;80` binary. See the [GPU BFS design](ParaCOSM/CSM/core/gpu/GPU_BFS_KERNEL_DESIGN.md)
and [query collections](ParaCOSM/CSM/docs/generated_query_sets/README.md).

### Input File Format
Both the input query graph and data graph are vertex- and edge-labeled. Each vertex is represented by a distinct unsigned integer (from 0 to 4294967295). There is at most one edge between two arbitrary vertices. 

#### Query Graph

Each line in the query graph file represent a vertex or an edge.

1. A vertex is represented by `v <vertex-id> <vertex-label>`;
2. An edge is represented by `e <vertex-id-1> <vertex-id-2> <edge-label>`.

The two endpoints of an edge must appear before the edge. For example, 

```
v 0 0
v 1 0
e 0 1 0
v 2 1
e 0 2 1
e 2 1 2
```

#### Initial Data Graph

The initial data graph file has the same format as the query graph file.

#### Graph Update Stream

Graph update stream is a collection of insertions and deletions of a vertex or an edge.

1. A vertex insertion is represented by `v <vertex-id> <vertex-label>`;
2. A vertex deletion is represented by `-v <vertex-id> <vertex-label>`;
3. An edge insertion is represented by `e <vertex-id-1> <vertex-id-2> <edge-label>`;
4. An edge deletion is represented by `-e <vertex-id-1> <vertex-id-2> <edge-label>`;

The vertex or edge to be deleted must exist in the graph, and the label must be the same as that in the graph. If an edge is inserted to the data graph, both its endpoints must exist. For example,

```
v 3 1
e 2 3 2
-v 2 1
-e 0 1 0
```


## Repository guide

| Area | Start here |
| --- | --- |
| CLI and algorithms | [Argument handling and dispatch](ParaCOSM/CSM/matching_executor/main.cpp) · [Matcher implementations](ParaCOSM/CSM/matching_executor/) |
| Execution | [Inter-update execution](ParaCOSM/CSM/core/inter_executor/) · [Inner-update kernels](ParaCOSM/CSM/core/inner_executor/) |
| Storage and inputs | [Graph representation](ParaCOSM/CSM/graph_storage/) · [Data formats](data/README.md) |
| Development | [CMake targets](ParaCOSM/CSM/CMakeLists.txt) · [Regression tests](ParaCOSM/CSM/tests/) |
| Research | [Safe Update experiment index](docs/README.md) · [Tutorials](tutorial/README.md) |

To add a matcher, implement the [matching interface](ParaCOSM/CSM/matching_executor/matching.h),
register the CLI option and add its sources to the corresponding CMake target.
The Makefile delegates to CMake.

## Dataset


The datasets and corresponding querysets used in our paper can be downloaded from
https://drive.google.com/drive/folders/1TufsHlMTar7gajpdRIu188P2VqBYdlL_?usp=sharing



## Acknowledgement


This project codes is adapted from [ContinuousSubgraphMatching](https://github.com/RapidsAtHKUST/ContinuousSubgraphMatching), 
which is licensed under the MIT License.  
We would like to thank the original authors for their great work.


## Citation

If you use `ParaCOSM` for your research, please cite our paper:

```bibtex
@inproceedings{lai2025paracosm,
  author    = {Haibin Lai and Sicheng Zhou and Site Fan and Zhuozhao Li},
  title     = {ParaCOSM: A Parallel Framework for Continuous Subgraph Matching},
  booktitle = {54th International Conference on Parallel Processing (ICPP '25)},
  year      = {2025},
  location  = {San Diego, CA, USA},
  doi       = {10.1145/3754598.3754603}
}
```
