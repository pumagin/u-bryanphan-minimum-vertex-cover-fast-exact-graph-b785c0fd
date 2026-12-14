# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/pumagin/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/pumagin/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover size for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only).

Approach: a minimum vertex cover is the complement of a maximum
independent set. Each graph is split into connected components; very
sparse components are solved by branch and bound (degree-at-most-one
vertices are always taken, otherwise branch on a maximum-degree vertex,
pruning with a greedy clique-cover bound), and the rest by a
maximum-clique search on the complement graph with a Tomita-style
colouring bound, where colour classes are extracted with bitmask
operations on Python integers. A greedy minimum-degree independent set
seeds the lower bound in both searches.

The program reads the single batch file from `MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes one answer per line to the matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (falling back to `/output`).

---

Built for [make.fun](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) — referral code `z9221bm1`.
