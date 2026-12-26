# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/Mastomy2/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/Mastomy2/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the 4x4 sliding puzzle in Python. It reads every board
in `/input/<id>.in` (four lines per board, to end of file) and writes one
minimum-move count per board to `/output/<id>.out`.

The heuristic is the maximum of four additive pattern-database readings:
two partitions of the 15 tiles into three groups of five, each read
as-is and under transposition of the board (the transposed partition
reuses the same tables). `table.txt` holds, for each group and each
placement of its five tiles, half the excess of the group's
pattern-database value (minimised over the blank position) over the
group's Manhattan distance, deflated and written as base64 text. A
reading's bound is the total Manhattan distance plus twice the summed
excesses.

Search is A* over buckets indexed by `f = g + h`, deepest node first
within a bucket, with a best-g table so a state reached more cheaply is
searched again. It ends only when the solved board is taken from the
bucket with the smallest `f`, so every answer is proven minimal by the
search itself. Group indices for all twelve readings are packed into
one integer per node and updated incrementally per move.
