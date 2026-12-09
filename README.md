# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/kampungamanah/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/kampungamanah/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

`main.py` (Python 3.13, standard library only) reads a batch of exact
0/1 knapsack cases from the single file in `/input` and writes one
maximum total value per case to the matching file in `/output`.

## How it works

Every case is tractable by at least one of four methods, so the solver
estimates the cost of each applicable method per case and runs the
cheapest:

- **Everything fits** — the answer is the sum of the usable values.
- **DP over capacities** — the whole DP table is packed into one big
  integer, one fixed-width field per capacity. A transition shifts the
  table by the item's weight in fields, adds the item's value to every
  field at once (a multiple of the repunit `1 + 2**F + 2**(2F) + ...`),
  and takes the element-wise maximum with a SWAR guard-bit comparison,
  so each item costs a handful of C-level big-integer operations
  instead of a Python loop over capacities. When the capacity is small
  and there are very many items, items are first compressed by weight,
  keeping only the most valuable `capacity // weight` of each weight.
- **DP over values** — the same packed table storing the minimum
  weight achieving each value, with an element-wise minimum.
- **Meet in the middle** — for at most about thirty usable items, both
  halves are enumerated, one is pruned to its Pareto frontier, and
  subsets are paired by binary search.

Field widths are chosen just wide enough that no field can overflow
into its neighbour. A sparse nondominated-frontier DP remains as a
fallback for shapes outside the guaranteed bounds.

## License

MIT — see [LICENSE](LICENSE).
