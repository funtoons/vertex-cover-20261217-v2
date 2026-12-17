# Minimum Vertex Cover — Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/funtoons/vertex-cover-20261217-v2/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/funtoons/vertex-cover-20261217-v2/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs (up to 40 vertices each),
written in pure Python 3.13 (standard library only).

The solver reads the single input file from the input directory
(`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes one answer per
graph, in input order, to the matching file in the output directory
(`MAKEFUN_OUTPUT_DIR`, falling back to `/output`).

Approach: bitmask adjacency, leaf/isolated reductions, connected-component
dispatch, König's theorem (maximum matching) for bipartite components, and a
bitset branch-and-bound maximum-clique search on the complement graph
(greedy-colouring bound) for the remaining cores. Deterministic and offline.
