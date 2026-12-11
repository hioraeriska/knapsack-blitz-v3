<!-- schedule: dev ends 2026-12-11T22:00Z, final heat net-null cpu_us -->
[![make.fun competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v3/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v3/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

# Sort-Merge Pareto MITM and Core-Fixed BnB Exact Knapsack v3

Exact 0/1 knapsack solver for the make.fun competition above, written in
Python 3.13 with the standard library only. It reads the batch of cases
from the single file in `/input` and writes one answer per case to the
matching file in `/output`.

Each case is dispatched by shape:

- all-fit and tiny cases take fast paths (capacity SWAR packed-field DP
  for tiny capacities);
- small capacities with many items keep only the best `cap // w` values
  of each weight, then run the SWAR DP;
- most cases run a Dantzig core branch-and-bound: ratio order, LP break
  item, greedy incumbents, exact reduced-cost fixing, and branching on
  the unfixed core (or a SWAR DP over the core when that is cheaper);
- tightly correlated cases with at most 30 items run a packed
  meet-in-the-middle whose enumeration sorts after every doubling, so
  timsort only merges two sorted runs, followed by Pareto frontier
  cuts and a two-pointer combination;
- value SWAR DP and uncapped branch-and-bound remain as exact
  fallbacks, so every case inside the published bounds is answered
  exactly and deterministically.
