"""Differential tests: solver vs brute-force permutations and known
closed-form answers, across every graph family in the bounty rules."""

import math
import os
import random
import sys
import unittest
from itertools import permutations

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import main as solver


def brute(d):
    n = len(d)
    best = None
    for perm in permutations(range(1, n)):
        tour = (0,) + perm
        cost = sum(d[tour[i]][tour[i - 1]] for i in range(n))
        if best is None or cost < best:
            best = cost
    return best


def random_graph(n, rng, lo=0, hi=1000000):
    d = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d[i][j] = d[j][i] = rng.randint(lo, hi)
    return d


def euclid_graph(n, rng, clusters=0):
    scale = 1000000
    if clusters:
        centers = [(rng.random() * scale, rng.random() * scale)
                   for _ in range(clusters)]
        points = []
        for _ in range(n):
            cx, cy = rng.choice(centers)
            points.append((cx + rng.gauss(0, scale * 0.03),
                           cy + rng.gauss(0, scale * 0.03)))
    else:
        points = [(rng.random() * scale, rng.random() * scale)
                  for _ in range(n)]
    return [[round(math.hypot(x1 - x2, y1 - y2)) for x2, y2 in points]
            for x1, y1 in points]


def planted_graph(n, rng):
    perm = list(range(n))
    rng.shuffle(perm)
    d = random_graph(n, rng, 500000, 1000000)
    for i in range(n):
        a, b = perm[i], perm[(i + 1) % n]
        d[a][b] = d[b][a] = rng.randint(0, 1000)
    return d


def line_graph(n, rng):
    xs = [rng.randint(0, 1000000) for _ in range(n)]
    return [[abs(a - b) for b in xs] for a in xs], 2 * (max(xs) - min(xs))


def tree_graph(n, rng):
    big = 10 ** 12
    d = [[big] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0
    weight = 0
    for i in range(1, n):
        parent = rng.randrange(i)
        w = rng.randint(1, 100000)
        d[i][parent] = d[parent][i] = w
        weight += w
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][k] + d[k][j] < d[i][j]:
                    d[i][j] = d[i][k] + d[k][j]
    return d, 2 * weight


class DifferentialTest(unittest.TestCase):
    def check_family(self, make, trials=30):
        rng = random.Random(20261218)
        for _ in range(trials):
            n = rng.randint(3, 9)
            d = make(n, rng)
            expected = brute(d)
            self.assertEqual(solver.solve_one(d), expected)
            self.assertEqual(solver.dp_split(d), expected)
            self.assertEqual(
                solver.branch_and_bound(d, 10 ** 9), expected)

    def test_random(self):
        self.check_family(lambda n, rng: random_graph(n, rng))

    def test_heavy(self):
        self.check_family(
            lambda n, rng: random_graph(n, rng, 900000, 1000000))

    def test_small(self):
        self.check_family(lambda n, rng: random_graph(n, rng, 1, 10))

    def test_tiny(self):
        self.check_family(lambda n, rng: random_graph(n, rng, 0, 2))

    def test_euclid(self):
        self.check_family(lambda n, rng: euclid_graph(n, rng))

    def test_clustered(self):
        self.check_family(lambda n, rng: euclid_graph(n, rng, clusters=3))

    def test_planted(self):
        self.check_family(planted_graph)


class KnownAnswerTest(unittest.TestCase):
    def test_brief_example(self):
        self.assertEqual(solver.solve_one(
            [[0, 10, 15, 20], [10, 0, 35, 25],
             [15, 35, 0, 30], [20, 25, 30, 0]]), 80)
        self.assertEqual(solver.solve_one(
            [[0, 5, 9], [5, 0, 2], [9, 2, 0]]), 16)

    def test_all_zero(self):
        for n in (3, 5, 16):
            d = [[0] * n for _ in range(n)]
            self.assertEqual(solver.solve_one(d), 0)

    def test_all_equal(self):
        for n in (3, 7, 16):
            d = [[0 if i == j else 777 for j in range(n)]
                 for i in range(n)]
            self.assertEqual(solver.solve_one(d), 777 * n)

    def test_line_is_twice_span(self):
        rng = random.Random(7)
        for n in (3, 8, 13, 16):
            d, expected = line_graph(n, rng)
            self.assertEqual(solver.solve_one(d), expected)

    def test_tree_is_twice_weight(self):
        rng = random.Random(11)
        for n in (3, 8, 13, 16):
            d, expected = tree_graph(n, rng)
            self.assertEqual(solver.solve_one(d), expected)

    def test_planted_zero_tour(self):
        rng = random.Random(13)
        n = 16
        perm = list(range(n))
        rng.shuffle(perm)
        d = random_graph(n, rng, 500000, 1000000)
        for i in range(n):
            a, b = perm[i], perm[(i + 1) % n]
            d[a][b] = d[b][a] = 0
        self.assertEqual(solver.solve_one(d), 0)

    def test_max_distance(self):
        # Every edge 1,000,000: answer 16,000,000, above the 10,000,000
        # a too-small infinity would cap at.
        n = 16
        d = [[0 if i == j else 1000000 for j in range(n)]
             for i in range(n)]
        self.assertEqual(solver.solve_one(d), 16000000)


if __name__ == "__main__":
    unittest.main()
