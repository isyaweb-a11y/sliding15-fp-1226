# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/isyaweb-a11y/sliding15-fp-1226/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/isyaweb-a11y/sliding15-fp-1226/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the 4x4 sliding 15-puzzle: for each board in the input
file it writes the minimum number of single-tile slides needed to reach
the solved board, proven optimal by its own search.

## Method

A* over single-tile slides, ordered by `f = g + h` with ties broken
toward the largest `g`. The bound `h` is the maximum of:

- an additive (disjoint) pattern database over the tile partition
  {1,2,3,5,6} / {4,7,8,11,12} / {9,10,13,14,15}, with the blank included
  in each table's state (`tables.txt`, precomputed, packed and compressed
  as base64 text);
- the same bound read on the transposed board, a second division of the
  tiles served by the same tables;
- walking distance over tile counts by goal row and by goal column
  (`wd.txt`).

Children are queued with the cheaper first reading plus walking distance;
the transposed reading is evaluated when a node is opened and the node is
requeued if its bound rises, so nodes are still opened in full-bound
order.

## Files

- `main.py` — the solver (Python 3.13, standard library only). Reads the
  single `/input/<id>.in` file (1–14 boards back to back) and writes
  `/output/<id>.out`, one minimum per line. `MAKEFUN_INPUT_DIR` /
  `MAKEFUN_OUTPUT_DIR` override the directories for local grading.
- `tables.txt` — pattern-database tables, base64 text.
- `wd.txt` — walking-distance table, base64 text.
