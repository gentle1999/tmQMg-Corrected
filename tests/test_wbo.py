"""Regression checks for the integer bond-order optimizer."""

import unittest
from collections import Counter
from itertools import product

from scripts.wbo import assign


class BondOrders(unittest.TestCase):
    ring = {(1, 2): 1, (2, 3): 2, (3, 4): 1, (1, 4): 2}
    values = {(1, 2): 1.9, (2, 3): 1.1, (3, 4): 1.9, (1, 4): 1.1}

    def test_switch_and_tie(self):
        valences = [3] * 4
        fitted, report = assign(set(self.ring), valences, self.values)
        opposite = {e: 3 - b for e, b in self.ring.items()}
        self.assertEqual(fitted, opposite)
        self.assertAlmostEqual(report["squared_error"], 0.04)
        self.assertEqual(report["observed"], 4)
        tied = dict.fromkeys(self.ring, 1.5)
        self.assertEqual(assign(set(self.ring), valences, tied)[0], self.ring)
        tied[1, 2] += 1e-12
        self.assertEqual(assign(set(self.ring), valences, tied)[0], opposite)

    def test_missing_or_impossible(self):
        missing = self.values.copy()
        del missing[1, 2]
        with self.assertRaisesRegex(ValueError, "Missing"):
            assign(set(self.ring), [3] * 4, missing)
        with self.assertRaises(ValueError):
            assign(set(self.ring), [3, 3, 3, 2], self.values)

    def test_acyclic_graph_from_valence_alone(self):
        orders, _ = assign({(1, 2), (2, 3)}, [3, 4, 1], {(1, 2): 2.7, (2, 3): 1.1})
        self.assertEqual(orders, {(1, 2): 3, (2, 3): 1})

    def test_fused_rings_against_exhaustive_search(self):
        graph = {
            (1, 2): 3,
            (2, 3): 1,
            (3, 4): 2,
            (1, 4): 1,
            (2, 5): 1,
            (5, 6): 2,
            (3, 6): 1,
        }
        values = self.values | {(2, 5): 1.8, (5, 6): 1.2, (3, 6): 1.6}

        def valences(orders):
            totals: Counter[int] = Counter()
            for edge, order in orders.items():
                for atom in edge:
                    totals[atom] += order
            return totals

        def score(orders):
            return sum((orders[e] - values[e]) ** 2 for e in graph)

        target = valences(graph)
        candidates = (
            dict(zip(graph, orders, strict=True))
            for orders in product((1, 2, 3), repeat=len(graph))
        )
        expected = min(score(g) for g in candidates if valences(g) == target)
        result, report = assign(set(graph), [target[i] for i in range(1, 7)], values)
        self.assertAlmostEqual(report["squared_error"], expected)
        self.assertEqual(valences(result), target)
        self.assertEqual(result[1, 2], 2)
        self.assertEqual(score(result), expected)
