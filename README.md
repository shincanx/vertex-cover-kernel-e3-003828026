# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-kernel-e3-003828026/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/shincanx/vertex-cover-kernel-e3-003828026/reward.svg)

Entry for the make.fun bounty [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` reads a batch of undirected graphs (up to 64 graphs, up to 40
vertices each) from `/input/<id>.in` and writes the exact minimum vertex
cover size of each graph to `/output/<id>.out`, one integer per line.

## Approach

Per connected component:

- **Leaf reduction** — some optimum cover contains a leaf's neighbour, so
  leaves peel off before any search.
- **Sparse components** — a two-colouring test detects bipartite graphs,
  where Koenig's theorem makes the minimum cover a maximum matching
  (greedy seed plus Kuhn augmenting paths).
- **Everything else** — a bitset maximum-clique branch-and-bound (MCQ)
  on the complement graph, since cover size = n − maximum independent
  set. Colour classes of the complement are cliques of the original
  graph, giving the pruning bound; a three-order greedy independent set
  seeds the incumbent.

Pure Python standard library, no network. MIT licensed.
