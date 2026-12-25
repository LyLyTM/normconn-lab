import random
import unittest
from fractions import Fraction
from math import sqrt

from normconn.core import (
    barbell, census, charpoly_normalized_laplacian, cheeger, compare_lambda2,
    compare_ng_max, complement, complete, complete_bipartite, cycle,
    degrees, disjoint_union, edge_count, empty, fiedler, graph_from_mask,
    hypercube, is_bipartite, is_connected, isolate_lambda2,
    kab_plus_isolated, kab_plus_isolated_lambda2, lambda2, lambda_max,
    mask_of, ng_pair, path, petersen, random_graph, spectrum, star,
    two_cliques,
)


class TestSpectra(unittest.TestCase):
    def test_known_spectra(self):
        self.assertAlmostEqual(lambda2(cycle(5)), (5 - sqrt(5)) / 4, places=12)
        self.assertAlmostEqual(lambda2(complete(5)), 1.25, places=12)
        self.assertAlmostEqual(lambda2(star(6)), 1.0, places=12)
        self.assertAlmostEqual(lambda2(complete_bipartite(2, 3)), 1.0, places=12)
        self.assertAlmostEqual(lambda2(path(5)), 1 - sqrt(2) / 2, places=12)
        self.assertAlmostEqual(lambda2(petersen()), 2 / 3, places=12)
        self.assertAlmostEqual(lambda_max(petersen()), 5 / 3, places=12)

    def test_disconnected_lambda2_zero(self):
        self.assertEqual(lambda2(two_cliques(3, 3)), 0.0)
        self.assertEqual(lambda2(empty(4)), 0.0)
        self.assertEqual(lambda2(kab_plus_isolated(3, 3)), 0.0)
        # complement of two cliques is complete bipartite, lambda_2 = 1
        self.assertAlmostEqual(ng_pair(two_cliques(3, 3))[1], 1.0, places=12)

    def test_bipartite_lambda_max_two(self):
        for g in [path(6), cycle(6), complete_bipartite(3, 4), hypercube(3)]:
            self.assertTrue(is_bipartite(g))
            self.assertAlmostEqual(lambda_max(g), 2.0, places=10)

    def test_spectrum_bounds_and_trace(self):
        rng = random.Random(7)
        for n in range(3, 10):
            for _ in range(20):
                g = random_graph(n, 0.5, rng)
                spec = spectrum(g)
                self.assertGreaterEqual(spec[0], -1e-9)
                self.assertLessEqual(spec[-1], 2 + 1e-9)
                # trace = number of non-isolated vertices
                self.assertAlmostEqual(
                    sum(spec), sum(1 for d in degrees(g) if d > 0), places=8)

    def test_complement_involution_and_mask_roundtrip(self):
        rng = random.Random(3)
        for n in range(2, 9):
            for _ in range(30):
                g = random_graph(n, 0.4, rng)
                self.assertEqual(complement(complement(g)), g)
                self.assertEqual(graph_from_mask(n, mask_of(g)), g)


class TestExact(unittest.TestCase):
    def test_charpoly_coefficients(self):
        # C5: x (x^2 - (5/2) x + 25/16)... expanded below, low -> high
        p = charpoly_normalized_laplacian(cycle(5))
        self.assertEqual(p[-1], Fraction(1))
        self.assertEqual(p[-2], Fraction(-5))
        self.assertEqual(p[0], Fraction(0))
        self.assertEqual(p[1], Fraction(25, 16))
        # star K1,4 spectrum 0,1,1,1,2
        p = charpoly_normalized_laplacian(star(5))
        self.assertEqual(p, [Fraction(0), Fraction(2), Fraction(-7),
                             Fraction(9), Fraction(-5), Fraction(1)])

    def test_charpoly_isolated_vertices(self):
        # K_{2,2} + isolated: eigenvalues 0 (x2), 1, 3/2, 3/2 of complement side;
        # here G itself: K2,2 spectrum 0,1,1,2 plus an extra 0
        p = charpoly_normalized_laplacian(kab_plus_isolated(2, 2))
        self.assertEqual(p[0], Fraction(0))
        self.assertEqual(p[1], Fraction(0))
        self.assertEqual(len(p), 6)

    def test_isolate_lambda2_contains_float(self):
        rng = random.Random(11)
        for n in range(4, 9):
            for _ in range(15):
                g = random_graph(n, 0.5, rng)
                lo, hi = isolate_lambda2(g, Fraction(1, 10 ** 9))
                self.assertLessEqual(float(lo), lambda2(g) + 1e-12)
                self.assertGreaterEqual(float(hi), lambda2(g) - 1e-12)
                self.assertLessEqual(hi - lo, Fraction(1, 10 ** 9))

    def test_isolate_disconnected_exact_zero(self):
        self.assertEqual(isolate_lambda2(two_cliques(2, 3)),
                         (Fraction(0), Fraction(0)))

    def test_compare_lambda2(self):
        self.assertEqual(compare_lambda2(cycle(5), path(5)), 1)
        self.assertEqual(compare_lambda2(path(5), cycle(5)), -1)
        self.assertEqual(compare_lambda2(cycle(5), complement(cycle(5))), 0)
        self.assertEqual(compare_lambda2(two_cliques(3, 3), cycle(6)), -1)
        self.assertEqual(compare_lambda2(two_cliques(3, 3), empty(6)), 0)

    def test_kab_plus_isolated_formula(self):
        for a in range(1, 8):
            for b in range(1, 8):
                g = kab_plus_isolated(a, b)
                self.assertAlmostEqual(
                    ng_pair(g)[1], kab_plus_isolated_lambda2(a, b), places=10)
        for m in range(1, 12):
            self.assertAlmostEqual(kab_plus_isolated_lambda2(m, m), 1 / m,
                                   places=12)

    def test_compare_ng_max(self):
        # n=5 optimum K_{2,2}+isolated (max 1/2) beats C5 (max ~0.691)
        self.assertEqual(compare_ng_max(kab_plus_isolated(2, 2), cycle(5)), -1)
        self.assertEqual(compare_ng_max(cycle(5), kab_plus_isolated(2, 2)), 1)


class TestCensusAndIdentities(unittest.TestCase):
    def test_census_n4_minmax(self):
        rows = census(4)
        best = min(max(r["lam"], r["lam_comp"]) for r in rows)
        self.assertAlmostEqual(best, 0.5, places=9)
        count = sum(1 for r in rows
                    if abs(max(r["lam"], r["lam_comp"]) - 0.5) < 1e-9)
        self.assertEqual(count, 12)  # labeled P4 and its complement

    def test_census_n5_minmax_is_kab_plus_isolated(self):
        rows = census(5)
        best = min(rows, key=lambda r: max(r["lam"], r["lam_comp"]))
        self.assertAlmostEqual(max(best["lam"], best["lam_comp"]), 0.5, places=9)
        self.assertFalse(best["connected"])

    def test_regular_complement_identity(self):
        # k-regular G, complement (n-1-k)-regular:
        # lambda_2(complement) = (n - k * lambda_max(G)) / (n - 1 - k)
        for g in [cycle(7), cycle(8), petersen(), hypercube(3)]:
            n = len(g)
            k = degrees(g)[0]
            rhs = (n - k * lambda_max(g)) / (n - 1 - k)
            self.assertAlmostEqual(lambda2(complement(g)), rhs, places=9)

    def test_cheeger_bounds(self):
        rng = random.Random(5)
        for n in range(4, 9):
            for _ in range(25):
                g = random_graph(n, 0.5, rng)
                if not is_connected(g):
                    continue
                h = float(cheeger(g))
                lam = lambda2(g)
                self.assertLessEqual(h * h / 2, lam + 1e-9)
                self.assertLessEqual(lam, 2 * h + 1e-9)

    def test_fiedler_known(self):
        self.assertAlmostEqual(fiedler(path(4)), 2 - sqrt(2), places=10)
        self.assertAlmostEqual(fiedler(complete(5)), 5.0, places=10)
        self.assertEqual(fiedler(two_cliques(2, 2)), 0.0)

    def test_disjoint_union(self):
        g = disjoint_union(complete(3), path(2))
        self.assertEqual(len(g), 5)
        self.assertEqual(edge_count(g), 4)
        self.assertFalse(is_connected(g))
        self.assertEqual(sorted(degrees(g)), [1, 1, 2, 2, 2])

    def test_barbell_complement(self):
        a, b = ng_pair(barbell(4, 4))
        self.assertGreater(a, 0)
        self.assertGreater(b, a)


if __name__ == "__main__":
    unittest.main()
