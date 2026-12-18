# Exact TSP Tour Blitz: Fastest Shortest Round-Trip

[![make.fun bounty](https://make.fun/badge/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb.svg)](https://make.fun/bounty/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb)
[![entry rank](https://make.fun/badge/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb/ming35753-g/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb/rank.svg)](https://make.fun/bounty/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb)
[![entry reward](https://make.fun/badge/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb/ming35753-g/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb/reward.svg)](https://make.fun/bounty/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb)

An exact solver for batches of weighted complete graphs with 3 to 16
cities: for each graph it outputs the minimum round-trip cost from
city 0 through every other city exactly once and back.

The solver picks its method per graph. Random, heavy, small-distance
and planted instances are proved optimal by a branch-and-bound search
with a degree lower bound, tour-reversal symmetry breaking and
state-dominance memoisation, seeded with a nearest-neighbour + 2-opt +
Or-opt upper bound. Metric instances (Euclidean, clustered, line and
tree distances), where that bound is weak, go straight to a
meet-in-the-middle Held-Karp dynamic programme that tabulates only
subsets of at most half the cities and joins the two halves of the
tour; the same DP is the fallback if branch-and-bound ever exceeds its
node cap, so every answer is exact with predictable worst-case time.

## Run

The program reads the single `.in` file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (default `/output`):

```sh
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=output python3 -P -s main.py
```

## Tests

```sh
python3 -m unittest discover -s tests -v
```

The tests check the solver against brute-force permutation search on
small instances of every graph family the bounty describes (random,
heavy, small, Euclidean, clustered, planted, line, tree, equal and
zero distances), against known closed-form answers, and against the
public examples.

Bounty page: https://make.fun/bounty/u-bryanphan-exact-tsp-tour-blitz-fastest-shortest-f734cedb
