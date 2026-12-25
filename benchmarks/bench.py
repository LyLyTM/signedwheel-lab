"""Benchmark / census tables for signedwheel-lab (10 tables).

Run: python3 -m benchmarks.bench
Every table asserts its claims while printing, so a clean run is also
a verification run.
"""

import itertools
import random
import time
from collections import Counter

from signedwheel.core import (
    bareiss_det, build_edges, canonical_edges, critical_group_factors,
    fib, group_order, lucas, nontrivial_factors, predicted_factors,
    random_edges, rank_Q, rank_mod, rim_product, sector_products,
    signed_laplacian, vertex_count,
)


def table1_canonical_census():
    print("== 1. Canonical census: all 2^n sector signings, group by rim product")
    for n in range(3, 9):
        seen = {}
        counts = Counter()
        for bits in itertools.product([1, -1], repeat=n):
            e = canonical_edges(n, list(bits))
            prod = rim_product(e)
            counts[prod] += 1
            seen.setdefault(prod, set()).add(
                tuple(x for x in critical_group_factors(n, e) if x != 1))
        assert all(len(v) == 1 for v in seen.values())
        print(f" n={n}: signings +:{counts[1]} -:{counts[-1]}  "
              f"pos={next(iter(seen[1]))}  neg={next(iter(seen[-1]))}")


def table2_random_full_signings():
    print("== 2. Random full signings (every edge signed): only rim product matters")
    rng = random.Random(20261226)
    for n in range(3, 11):
        bad = 0
        for _ in range(40):
            e = random_edges(n, rng=rng)
            if critical_group_factors(n, e) != predicted_factors(n, rim_product(e)):
                bad += 1
        assert bad == 0
        print(f" n={n}: 40 random signings, 0 deviations from rim-product formula")


def table3_closed_form():
    print("== 3. Closed form vs matrix, n=3..14 (Fibonacci/Lucas pair)")
    for n in range(3, 15):
        row = []
        for bits in ([1] * n, [-1] + [1] * (n - 1)):
            e = canonical_edges(n, bits)
            f = critical_group_factors(n, e)
            assert f == predicted_factors(n, rim_product(e))
            row.append(tuple(x for x in f if x != 1)[-2:])
        print(f" n={n}: F={fib(n)} L={lucas(n)}  pos pair={row[0]}  neg pair={row[1]}")


def table4_subdivision_scaling():
    print("== 4. Subdivision ablation sub=0..5: factor (sub+1) scaling")
    for sub in range(0, 6):
        L = sub + 1
        for n in range(3, 8):
            for bits in ([1] * n, [-1] + [1] * (n - 1)):
                e = canonical_edges(n, bits, sub=sub)
                assert critical_group_factors(n, e, sub=sub) == \
                    predicted_factors(n, rim_product(e), sub=sub)
        e = canonical_edges(6, [1] * 6, sub=sub)
        print(f" sub={sub} (path length {L}): n=6 pos nontrivial="
              f"{nontrivial_factors(signed_laplacian(6, e, sub))}")


def table5_sector_vs_rim():
    print("== 5. Sector products vary freely; only their product (= rim) matters")
    for n in (6, 8):
        by_prod = {}
        for bits in itertools.product([1, -1], repeat=n):
            e = canonical_edges(n, list(bits))
            assert sector_products(n, e) == list(bits)
            by_prod.setdefault(rim_product(e), set()).add(bits)
        print(f" n={n}: {len(by_prod[1])} sector patterns with rim +1 and "
              f"{len(by_prod[-1])} with rim -1, one group each (table 1)")


def table6_sink_ablation():
    print("== 6. Sink ablation: delete each vertex in turn (canonical signings)")
    for n in (4, 5, 6):
        for bits, label in (([1] * n, "pos"), ([-1] + [1] * (n - 1), "neg")):
            e = canonical_edges(n, bits)
            groups = Counter(
                nontrivial_factors(signed_laplacian(n, e, 2, d))
                for d in range(vertex_count(n)))
            hub = nontrivial_factors(signed_laplacian(n, e, 2, 0))
            print(f" n={n} {label}: {len(groups)} distinct groups over "
                  f"{vertex_count(n)} sinks; hub group count={groups[hub]}")


def table7_special_signings():
    print("== 7. All-plus / all-minus / alternating rim signings")
    for n in range(3, 10):
        allminus = build_edges(n, rim_signs=[[-1] * 3 for _ in range(n)],
                               spoke_signs=[[-1] * 3 for _ in range(n)])
        alt = canonical_edges(n, [(-1) ** i for i in range(n)])
        for e in (allminus, alt):
            assert critical_group_factors(n, e) == \
                predicted_factors(n, rim_product(e))
        print(f" n={n}: all-minus rim product={rim_product(allminus)}, "
              f"alternating rim product={rim_product(alt)}, both fit formula")


def table8_order_exponent_generators():
    print("== 8. Order, exponent, minimal generators (corank mod p)")
    for n in range(3, 11):
        e = canonical_edges(n, [-1] + [1] * (n - 1))
        L = signed_laplacian(n, e)
        f = nontrivial_factors(L)
        assert abs(bareiss_det(L)) == group_order(n, -1)
        coranks = {p: len(L) - rank_mod(L, p) for p in (3, 5)}
        print(f" n={n}: order={group_order(n, -1)} exponent={f[-1]} "
              f"nontrivial factors={len(f)} corank mod3={coranks[3]} "
              f"corank mod5={coranks[5]}")


def table9_pell_and_det_ratio():
    print("== 9. Pell identity and determinant ratio between the two cases")
    for n in range(3, 16):
        assert lucas(n) ** 2 - 5 * fib(n) ** 2 == 4 * (-1) ** n
        equal_order = 3 ** n * lucas(n) ** 2
        ratio_order = 3 ** n * 5 * fib(n) ** 2
        print(f" n={n}: L^2-5F^2={lucas(n)**2 - 5*fib(n)**2:+d}  "
              f"order(equal case)={equal_order}  order(ratio case)={ratio_order}")


def table10_full_laplacian():
    print("== 10. Full Laplacian: balanced (all sector +) iff singular")
    for n in (4, 5, 6, 7):
        cases = [([1] * n, "balanced"), ([-1] + [1] * (n - 1), "one neg sector"),
                 ([-1, -1] + [1] * (n - 2), "two neg sectors, rim +")]
        for bits, label in cases:
            e = canonical_edges(n, bits)
            L = signed_laplacian(n, e, 2, delete=None)
            r = rank_Q(L)
            print(f" n={n} {label}: rim={rim_product(e):+d} "
                  f"rank={r}/{len(L)}")
            assert (r == len(L) - 1) == all(s == 1 for s in sector_products(n, e))


def main():
    t0 = time.time()
    for fn in (table1_canonical_census, table2_random_full_signings,
               table3_closed_form, table4_subdivision_scaling,
               table5_sector_vs_rim, table6_sink_ablation,
               table7_special_signings, table8_order_exponent_generators,
               table9_pell_and_det_ratio, table10_full_laplacian):
        fn()
    print(f"All tables OK in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
