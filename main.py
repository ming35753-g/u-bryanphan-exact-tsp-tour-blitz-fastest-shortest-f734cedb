"""Exact TSP solver for the make.fun "Exact TSP Tour Blitz" bounty.

Reads one input file (the only file in $MAKEFUN_INPUT_DIR, default /input)
holding T weighted complete graphs (3..16 cities, symmetric distances) and
writes, per graph, the exact minimum round-trip cost from city 0 to the
matching file in $MAKEFUN_OUTPUT_DIR (default /output).

Strategy, chosen per graph because the hidden set mixes graph families:

* A branch-and-bound search (degree lower bound, tour-reversal symmetry
  breaking, and state-dominance memoisation) seeded with a nearest
  neighbour + 2-opt + Or-opt upper bound.  On random, heavy, small-distance
  and planted instances this proves optimality in a few thousand nodes,
  far faster than any subset DP.
* A meet-in-the-middle Held-Karp DP as the guaranteed fallback: DP tables
  are built only for subsets of at most ceil(m/2) of the m = n-1 non-zero
  cities, then the two halves of the tour are joined.  This is exact for
  every instance and its cost is predictable, so metric instances (where
  the degree bound is weak: Euclidean, clustered, line and tree metrics)
  go straight to it, and branch-and-bound runs under a node cap after
  which the DP takes over.
"""

import os
from itertools import combinations
from operator import add

INF = 10 ** 9
BIT = [1 << i for i in range(20)]

# Branch-and-bound node caps by city count.  A node costs a few
# microseconds; the cap bounds the wasted work before the DP fallback to
# roughly a third of the DP's own cost at that size.
NODE_CAP = {11: 4000, 12: 6000, 13: 9000, 14: 14000, 15: 20000, 16: 28000}


def dp_split(d):
    """Exact optimum via Held-Karp DP over subsets of at most half the
    non-zero cities, joined in the middle.

    dp[mask][j] is the cheapest path from city 0 visiting exactly the
    cities of mask (cities 1..n-1 renumbered 0..m-1) and ending at j.
    A tour split after |S| cities is 0 -> ... -> a -> b -> ... -> 0 with
    a in S and b in the complement; the second half reversed is a path
    from 0 through the complement ending at b, so its cost is at least
    dp[complement][b], and joining the two optimal halves with edge
    a-b gives a real tour.  Hence minimising
    dp[S][a] + d[a][b] + dp[complement][b] over S, a, b is exact while
    only subsets of size <= ceil(m/2) are ever tabulated.
    """
    n = len(d)
    m = n - 1
    size = 1 << m
    half = (m + 1) // 2
    # cols[j][k] = distance from city k+1 to city j+1 (transpose in C).
    cols = list(zip(*[row[1:] for row in d[1:]]))
    dp = [[INF] * m for _ in range(size)]
    for j in range(m):
        dp[BIT[j]][j] = d[0][j + 1]
    _min = min
    _map = map
    _add = add
    bit = BIT
    for s in range(2, half + 1):
        for subset in combinations(range(m), s):
            mask = 0
            for j in subset:
                mask |= bit[j]
            row = dp[mask]
            for j in subset:
                # Entries dp[prev][k] for k outside prev are INF, so the
                # minimum over the whole row is the Held-Karp recurrence.
                row[j] = _min(_map(_add, dp[mask ^ bit[j]], cols[j]))
    full = size - 1
    best = INF
    for subset in combinations(range(m), m - half):
        mask = 0
        for j in subset:
            mask |= bit[j]
        comp = full ^ mask
        row_s = dp[mask]
        row_c = dp[comp]
        rest = comp
        while rest:
            low = rest & -rest
            b = low.bit_length() - 1
            rest ^= low
            value = _min(_map(_add, row_s, cols[b])) + row_c[b]
            if value < best:
                best = value
    return best


def _tour_cost(d, tour):
    total = 0
    for i in range(len(tour)):
        total += d[tour[i]][tour[i - 1]]
    return total


def _two_opt(d, tour):
    """First-improvement 2-opt; tour[0] stays city 0."""
    n = len(tour)
    improved = True
    while improved:
        improved = False
        for a in range(1, n - 1):
            before = tour[a - 1]
            head = tour[a]
            cut = d[before][head]
            for b in range(a + 1, n):
                tail = tour[b]
                after = tour[b + 1] if b + 1 < n else tour[0]
                if d[before][tail] + d[head][after] < cut + d[tail][after]:
                    tour[a:b + 1] = tour[a:b + 1][::-1]
                    improved = True
                    break
            if improved:
                break
    return tour


def upper_bound(d):
    """Best tour cost found by nearest neighbour from every start,
    2-opt on each, and Or-opt (moving runs of 1..3 cities) on the best."""
    n = len(d)
    best = INF
    best_tour = None
    for start in range(n):
        tour = [start]
        seen = BIT[start]
        cur = start
        while len(tour) < n:
            row = d[cur]
            nxt = -1
            nxt_dist = INF
            for x in range(n):
                if not seen & BIT[x] and row[x] < nxt_dist:
                    nxt_dist = row[x]
                    nxt = x
            tour.append(nxt)
            seen |= BIT[nxt]
            cur = nxt
        i = tour.index(0)
        tour = _two_opt(d, tour[i:] + tour[:i])
        cost = _tour_cost(d, tour)
        if cost < best:
            best = cost
            best_tour = tour
    tour = best_tour
    improved = True
    while improved:
        improved = False
        base = _tour_cost(d, tour)
        for length in (1, 2, 3):
            for a in range(1, n - length + 1):
                segment = tour[a:a + length]
                rest = tour[:a] + tour[a + length:]
                for b in range(1, len(rest)):
                    candidate = rest[:b] + segment + rest[b:]
                    if _tour_cost(d, candidate) < base:
                        tour = candidate
                        improved = True
                        break
                if improved:
                    break
            if improved:
                break
    return _tour_cost(d, tour)


class _NodeCapExceeded(Exception):
    pass


def branch_and_bound(d, node_cap):
    """Exact optimum by DFS branch-and-bound, or None if the node cap is
    exceeded (the caller then falls back to the DP).

    Lower bound for the unfinished path cur -> (unvisited) -> 0: every
    unvisited city has degree 2 in it, cur and 0 have degree 1, so the
    sum of the two cheapest allowed edges at each unvisited city plus
    the cheapest allowed edge at cur and at 0 is at most twice the
    remaining cost.  Tour reversal is broken by requiring the first
    city after 0 to be smaller than the last city before returning.
    A state (visited mask, current city) reached before with no larger
    cost and no larger first city dominates the current path.
    """
    n = len(d)
    best = upper_bound(d)
    neighbours = [sorted(range(n), key=lambda x, i=i: d[i][x])
                  for i in range(n)]
    # (distance, city) pairs in increasing distance, for bound scans.
    sorted_edges = [[(d[i][x], x) for x in neighbours[i] if x != i]
                    for i in range(n)]
    full = (1 << n) - 1
    nodes = 0
    seen = {}

    def dfs(cur, mask, cost, first):
        nonlocal best, nodes
        nodes += 1
        if nodes > node_cap:
            raise _NodeCapExceeded
        if first >= 0:
            key = (mask << 4) | cur
            packed = seen.get(key)
            if packed is not None:
                stored_cost = packed >> 5
                stored_first = (packed & 31) - 1
                if stored_cost <= cost and stored_first <= first:
                    return
                if cost < stored_cost or (
                        cost == stored_cost and first < stored_first):
                    seen[key] = (cost << 5) | (first + 1)
            else:
                seen[key] = (cost << 5) | (first + 1)
        unvisited = full ^ mask
        if not unvisited:
            total = cost + d[cur][0]
            if total < best:
                best = total
            return
        allowed = unvisited | BIT[cur] | 1
        limit = 2 * (best - cost)
        total = 0
        rest = unvisited
        while rest:
            low = rest & -rest
            v = low.bit_length() - 1
            rest ^= low
            taken = 0
            for dist, x in sorted_edges[v]:
                if allowed & BIT[x]:
                    total += dist
                    taken += 1
                    if taken == 2:
                        break
            if total >= limit:
                return
        for dist, x in sorted_edges[cur]:
            if unvisited & BIT[x]:
                total += dist
                break
        if total >= limit:
            return
        for dist, x in sorted_edges[0]:
            if unvisited & BIT[x]:
                total += dist
                break
        if total >= limit:
            return
        row = d[cur]
        if unvisited & (unvisited - 1) == 0:
            last = unvisited.bit_length() - 1
            if last < first:
                return
            total = cost + row[last] + d[last][0]
            if total < best:
                best = total
            return
        for x in neighbours[cur]:
            if not mask & BIT[x]:
                dfs(x, mask | BIT[x], cost + row[x],
                    first if first >= 0 else x)

    try:
        dfs(0, 1, 0, -1)
    except _NodeCapExceeded:
        return None
    return best


def _looks_metric(d):
    """True when distances (nearly) satisfy the triangle inequality and
    vary widely -- Euclidean, clustered, line and tree metrics, where
    the degree bound is weak and the DP is the better tool.  A slack of
    2 absorbs rounding of Euclidean distances to integers.  Heavy
    instances (all edges within a factor of two) stay with
    branch-and-bound, whose bound is strong there."""
    n = len(d)
    smallest = INF
    largest = 0
    for i in range(n):
        for j in range(i + 1, n):
            value = d[i][j]
            if value < smallest:
                smallest = value
            if value > largest:
                largest = value
    if largest == 0 or smallest * 2 >= largest:
        return False
    for i in range(n):
        row_i = d[i]
        for j in range(i + 1, n):
            direct = row_i[j]
            for k in range(n):
                if k != i and k != j and direct > row_i[k] + d[k][j] + 2:
                    return False
    return True


def solve_one(d):
    n = len(d)
    if n <= 10 or _looks_metric(d):
        return dp_split(d)
    result = branch_and_bound(d, NODE_CAP.get(n, 28000))
    if result is None:
        return dp_split(d)
    return result


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [name for name in os.listdir(input_dir)
             if name.endswith(".in")]
    names.sort()
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        n = numbers[pos]
        pos += 1
        d = [numbers[pos + i * n:pos + (i + 1) * n] for i in range(n)]
        pos += n * n
        answers.append(str(solve_one(d)))
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
