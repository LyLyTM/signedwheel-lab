import itertools
import random
import unittest

from signedwheel.core import (
    bareiss_det, build_edges, canonical_edges, critical_group_factors,
    factorize, fib, group_order, lucas, nontrivial_factors,
    padic_exponents, predicted_factors, random_edges, rank_Q, rank_mod,
    rim_product, sector_products, signed_laplacian, smith_invariant_factors,
    snf_slow, switch_edges, vertex_count,
)


class TestSmithMethod(unittest.TestCase):
    def test_padic_matches_determinantal_divisors(self):
        # D_k = gcd of k x k minors; invariant factor d_k = D_k / D_{k-1}
        from math import gcd
        rng = random.Random(7)
        checked = 0
        while checked < 30:
            m = rng.randint(2, 5)
            A = [[rng.randint(-5, 5) for _ in range(m)] for _ in range(m)]
            if bareiss_det(A) == 0:
                continue
            divisors = [1]
            for k in range(1, m + 1):
                g = 0
                for rows in itertools.combinations(range(m), k):
                    for cols in itertools.combinations(range(m), k):
                        sub = [[A[i][j] for j in cols] for i in rows]
                        g = gcd(g, bareiss_det(sub))
                divisors.append(abs(g))
            expected = [divisors[k] // divisors[k - 1]
                        for k in range(1, m + 1)]
            self.assertEqual(smith_invariant_factors(A), expected)
            self.assertEqual(snf_slow(A), expected)
            checked += 1

    def test_known_matrices(self):
        self.assertEqual(smith_invariant_factors([[2, 0], [0, 3]]), [1, 6])
        self.assertEqual(smith_invariant_factors([[2, 4], [6, 8]]), [2, 4])
        self.assertEqual(bareiss_det([[1, 2], [3, 4]]), -2)
        self.assertEqual(factorize(360), {2: 3, 3: 2, 5: 1})
        self.assertEqual(padic_exponents([[6, 0], [0, 10]], 2), [1, 1])

    def test_singular_rejected(self):
        with self.assertRaises(ValueError):
            smith_invariant_factors([[1, 2], [2, 4]])


class TestGraph(unittest.TestCase):
    def test_counts(self):
        for n in range(3, 8):
            e = build_edges(n)
            self.assertEqual(vertex_count(n), 5 * n + 1)
            self.assertEqual(len(e), 6 * n)
            self.assertEqual(sum(1 for x in e if x[3] == "rim"), 3 * n)
            L = signed_laplacian(n, e)
            self.assertEqual(len(L), 5 * n)
            # unsigned: row sums are 1 exactly on spoke neighbours of hub
            self.assertEqual(sorted(sum(r) for r in L), [0] * (5 * n - n) + [1] * n)

    def test_rim_and_sector_products(self):
        e = canonical_edges(5, [-1, -1, 1, 1, 1])
        self.assertEqual(rim_product(e), 1)
        self.assertEqual(sector_products(5, e), [-1, -1, 1, 1, 1])
        # product of sector products = rim product (spokes counted twice)
        rng = random.Random(3)
        for _ in range(20):
            e = random_edges(6, rng=rng)
            p = 1
            for s in sector_products(6, e):
                p *= s
            self.assertEqual(p, rim_product(e))


class TestClosedForm(unittest.TestCase):
    def test_formula_representatives(self):
        for n in range(3, 13):
            for bits in ([1] * n, [-1] + [1] * (n - 1)):
                prod = rim_product(canonical_edges(n, bits))
                self.assertEqual(
                    critical_group_factors(n, canonical_edges(n, bits)),
                    predicted_factors(n, prod))

    def test_canonical_census_only_rim_product(self):
        for n in range(3, 9):
            seen = {}
            for bits in itertools.product([1, -1], repeat=n):
                e = canonical_edges(n, list(bits))
                f = tuple(critical_group_factors(n, e))
                seen.setdefault(rim_product(e), set()).add(f)
            self.assertEqual(len(seen[1]), 1)
            self.assertEqual(len(seen[-1]), 1)
            self.assertNotEqual(seen[1], seen[-1])

    def test_random_full_signings_only_rim_product(self):
        rng = random.Random(11)
        for n in range(3, 10):
            for _ in range(25):
                e = random_edges(n, rng=rng)
                self.assertEqual(critical_group_factors(n, e),
                                 predicted_factors(n, rim_product(e)))

    def test_switching_invariance(self):
        rng = random.Random(5)
        for n in (4, 6):
            e = random_edges(n, rng=rng)
            tau = [rng.choice([1, -1]) for _ in range(vertex_count(n))]
            e2 = switch_edges(e, tau)
            self.assertEqual(rim_product(e), rim_product(e2))
            self.assertEqual(critical_group_factors(n, e),
                             critical_group_factors(n, e2))

    def test_equal_vs_ratio_cases(self):
        # negative rim product: equal pair for even n, ratio 5 for odd n
        for n in range(3, 11):
            f = predicted_factors(n, -1)
            if n % 2 == 0:
                self.assertEqual(f[-1], f[-2])
                self.assertEqual(f[-1], 3 * lucas(n))
            else:
                self.assertEqual(f[-1], 5 * f[-2])
                self.assertEqual(f[-2], 3 * fib(n))
            g = predicted_factors(n, 1)
            if n % 2 == 1:
                self.assertEqual(g[-1], g[-2])
            else:
                self.assertEqual(g[-1], 5 * g[-2])

    def test_order_formula(self):
        for n in range(3, 15):
            for prod in (1, -1):
                prod_factors = 1
                for f in predicted_factors(n, prod):
                    prod_factors *= f
                self.assertEqual(prod_factors, group_order(n, prod))
            e = canonical_edges(n, [1] * n)
            self.assertEqual(abs(bareiss_det(signed_laplacian(n, e))),
                             group_order(n, 1))

    def test_pell_identity(self):
        for n in range(3, 30):
            self.assertEqual(lucas(n) ** 2 - 5 * fib(n) ** 2,
                             4 * (-1) ** n)


class TestSubdivision(unittest.TestCase):
    def test_scaling_in_subdivision_length(self):
        for sub in range(0, 6):
            for n in range(3, 8):
                for bits in ([1] * n, [-1] + [1] * (n - 1)):
                    e = canonical_edges(n, bits, sub=sub)
                    self.assertEqual(
                        critical_group_factors(n, e, sub=sub),
                        predicted_factors(n, rim_product(e), sub=sub))


class TestAblations(unittest.TestCase):
    def test_sink_choice_signed(self):
        # unsigned (all +): every sink gives the same group
        n = 5
        e = canonical_edges(n, [1] * n)
        groups = {nontrivial_factors(signed_laplacian(n, e, 2, d))
                  for d in range(vertex_count(n))}
        self.assertEqual(len(groups), 1)
        # canonical negative: hub is the unique sink giving the
        # rim-product group; other sinks give many other groups
        e = canonical_edges(n, [-1] + [1] * (n - 1))
        hub = nontrivial_factors(signed_laplacian(n, e, 2, 0))
        others = [nontrivial_factors(signed_laplacian(n, e, 2, d))
                  for d in range(1, vertex_count(n))]
        self.assertNotIn(hub, others)
        self.assertGreaterEqual(len(set(others)), 8)

    def test_all_minus_signing(self):
        for n in range(3, 9):
            e = build_edges(n, rim_signs=[[-1] * 3 for _ in range(n)],
                            spoke_signs=[[-1] * 3 for _ in range(n)])
            self.assertEqual(rim_product(e), (-1) ** n)
            self.assertEqual(critical_group_factors(n, e),
                             predicted_factors(n, (-1) ** n))

    def test_full_laplacian_rank(self):
        # balanced (all sector products +) <=> full Laplacian singular
        for n in (4, 5, 6):
            e = canonical_edges(n, [1] * n)
            L = signed_laplacian(n, e, 2, delete=None)
            self.assertEqual(rank_Q(L), len(L) - 1)
            e = canonical_edges(n, [-1, -1] + [1] * (n - 2))
            self.assertEqual(rim_product(e), 1)
            L = signed_laplacian(n, e, 2, delete=None)
            self.assertEqual(rank_Q(L), len(L))

    def test_min_generators_mod3(self):
        # exactly n invariant factors exceed 1; all divisible by 3 in
        # the 2-subdivided case, so corank mod 3 is n
        for n in range(3, 9):
            e = canonical_edges(n, [1] * n)
            L = signed_laplacian(n, e)
            self.assertEqual(len(L) - rank_mod(L, 3), n)
            f = nontrivial_factors(L)
            self.assertEqual(len(f), n)
            self.assertTrue(all(x % 3 == 0 for x in f))


if __name__ == "__main__":
    unittest.main()
