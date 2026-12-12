# Maze Blitz 64 — fastest Python solver

Entry for the make.fun bounty "64 Maze Blitz: fastest Python solver wins"
by bryanphan: https://make.fun/competitions/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142

`main.py` (Python 3.13, standard library only, no network) reads the
single input file in `/input/*.in` and writes answers to
`/output/<id>.out`. Input: `T` cases, each `R C` followed by `R` rows
of `#`, `.`, `S`, `E`. Output: one shortest-path length per case, or
`-1` when `E` is unreachable from `S`.

## Approach

Hybrid solver, chosen per grid by open-cell density:

- Dense grids (>= 56% open): bitboard BFS. The grid becomes one big
  integer with stride `C+1` (the newline column is a wall), so each
  BFS layer is a few C-speed shifts and ANDs over the whole board.
  If the frontier stays tiny at layer checkpoints (serpentine-like
  grids with huge diameters), it falls back to the scalar solver.
- Sparse / maze-like grids (< 56% open): bidirectional BFS over a
  wall-padded bytearray with a single signed distance array,
  expanding the smaller frontier one level at a time.

Verified against a naive BFS on 670 randomized cases (random walls
at several densities, perfect mazes, serpentines, edge sizes from
2x2 to 120x120) with zero mismatches. Local benchmarks (17 grids of
120x120, ~245k cells): open ~6 ms, random 30% walls ~8 ms, perfect
maze ~40 ms, serpentine ~75 ms.
