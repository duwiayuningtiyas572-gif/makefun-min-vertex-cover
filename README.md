# makefun-min-vertex-cover

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/duwiayuningtiyas572-gif/makefun-min-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/duwiayuningtiyas572-gif/makefun-min-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs of up to 40 vertices, in pure-stdlib Python (`main.py`, run as `python3 -P -s main.py`; it reads the batch from the single file in `/input` and writes one answer per graph to `/output`). Adjacency is stored as Python-int bitmasks throughout.

## Method

Each graph is split into connected components, solved apart and summed:

- **Bipartite components** (trees and forests included) are answered by König's theorem — the size of a maximum matching, found by a bitset-BFS two-colouring, a greedy pre-match and Kuhn augmenting paths.
- **Kernelisation** shrinks the rest before search: isolated vertices and leaves join the independent set (leaves in batch, with their neighbours removed), and a degree-2 vertex whose neighbours are non-adjacent is folded together with them into a single vertex, which preserves the optimum with a +1 offset.
- **The remaining core** is solved as a maximum clique in the complement graph (`cover = N - alpha`) by a bitset branch-and-bound in the BBMC style: a greedy colouring of the candidate set supplies the bound and vertices branch in reverse colour order. A greedy independent set seeds the incumbent (dynamic minimum-degree on sparse graphs, static degree order on denser ones), and sparse heterogeneous graphs are first relabelled by degree so the colouring picks the complement's high-degree vertices early.

Everything is exact and deterministic; duplicate edges collapse into the bitmask.

## Verification and timing (local, Python 3.12)

- All 3 public examples pass byte-for-byte, including under a simulated grader run (cwd `/`, empty environment, stdin closed, `/input` → `/output`, `python3 -P -s main.py`), and two runs produce identical bytes.
- `test_main.py` checks the solver against brute force on 600 random graphs of 1–16 vertices at densities from 0 to 1, plus paths, cycles, stars, cliques and empty graphs, and a batch with duplicate edges: all pass.
- The practice batch (38 random regular graphs of 40 vertices) solves in about 39 ms including parsing. On synthetic 64-graph batches modelled on the brief (best of repeated runs): random regular degree 3–6 about 80 ms, triangle-free about 85 ms, sparse about 22 ms, medium density about 21 ms, dense about 7 ms, bipartite about 7 ms, disjoint-union traps about 7 ms — all far inside the 1.9 s per-test cap.

## Run

```sh
python3 main.py < sample.txt   # local check via stdin/stdout
python3 test_main.py           # brute-force tests
```

In grading, the program instead reads `/input/<id>.in` and writes `/output/<id>.out`.

---

<sub>Entered on [make.fun](https://make.fun/?ref=duwi-ayuningtiyas)</sub>
