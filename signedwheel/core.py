"""Critical groups of signed subdivided wheels, computed exactly.

Self-formalised from the abstract of Inagaki--Sun (arXiv:2612.40297).
Only the abstract was read; the conventions below are the lab's own and
are stated explicitly so every number can be checked against them.

Graph: wheel with hub 0 and rim vertices v_0..v_{n-1}; every spoke and
every rim edge is subdivided ``sub`` times (the paper's case is
``sub = 2``), so each spoke/rim segment is a path of length
``L = sub + 1``.  Every edge carries a sign in {+1, -1}.

Signed Laplacian: L[i][i] = degree(i), L[i][j] = -sign(edge i-j).
Reduced Laplacian: delete the hub row/column (hub = sink).
Critical group: cokernel Z^m / L_red Z^m, described by the Smith
normal form invariant factors of L_red.

Smith factors are computed exactly without a generic SNF routine:
|det| by Bareiss fraction-free elimination, then for each prime
p | det the p-adic Smith exponents by valuation-pivot elimination over
the local ring Z_(p), carried out modulo p**v_p(det) (every quotient
used has non-negative p-adic valuation, so the operations are integral
in Z_(p) and preserve the p-part of the cokernel).  Primes
not dividing det contribute exponent 0 everywhere.  Combining the
p-parts gives the invariant factors.  A slow textbook SNF is included
only to cross-check the p-adic method on small matrices in tests.
"""

from fractions import Fraction
from math import gcd
import random


# ---------------------------------------------------------------- graph

def vertex_count(n, sub=2):
    return 1 + n + 2 * sub * n


def _rim(n, i):
    return 1 + i


def _spoke_sub(n, sub, i, s):
    return 1 + n + i * sub + s


def _rim_sub(n, sub, i, s):
    return 1 + n + sub * n + i * sub + s


def build_edges(n, sub=2, rim_signs=None, spoke_signs=None):
    """Edges as (u, v, sign, kind, sector); kind in {'spoke', 'rim'}.

    rim_signs[i] / spoke_signs[i]: list of sub+1 signs along segment i
    (default all +1).  Sector i is the cycle hub -> v_i -> v_{i+1} -> hub.
    """
    if n < 3:
        raise ValueError("wheel needs n >= 3 spokes")
    edges = []
    for i in range(n):
        path = [0] + [_spoke_sub(n, sub, i, s) for s in range(sub)] + [_rim(n, i)]
        signs = spoke_signs[i] if spoke_signs else [1] * (sub + 1)
        for e in range(sub + 1):
            edges.append((path[e], path[e + 1], signs[e], "spoke", i))
    for i in range(n):
        path = ([_rim(n, i)] + [_rim_sub(n, sub, i, s) for s in range(sub)]
                + [_rim(n, (i + 1) % n)])
        signs = rim_signs[i] if rim_signs else [1] * (sub + 1)
        for e in range(sub + 1):
            edges.append((path[e], path[e + 1], signs[e], "rim", i))
    return edges


def canonical_edges(n, sector_bits, sub=2):
    """Switching-normal form: spokes all +, rim segment i has signs
    [1]*sub + [sector_bits[i]], so the rim-sign product is prod(bits)
    and sector i's cycle product is sector_bits[i]."""
    rim = [[1] * sub + [b] for b in sector_bits]
    return build_edges(n, sub=sub, rim_signs=rim)


def random_edges(n, sub=2, rng=None):
    rng = rng or random.Random()
    rim = [[rng.choice([1, -1]) for _ in range(sub + 1)] for _ in range(n)]
    spoke = [[rng.choice([1, -1]) for _ in range(sub + 1)] for _ in range(n)]
    return build_edges(n, sub=sub, rim_signs=rim, spoke_signs=spoke)


def rim_product(edges):
    p = 1
    for _, _, s, kind, _ in edges:
        if kind == "rim":
            p *= s
    return p


def sector_products(n, edges):
    """Cycle sign product of each sector hub-v_i-v_{i+1}-hub."""
    prod = [1] * n
    for _, _, s, kind, sector in edges:
        if kind == "rim":
            prod[sector] *= s
        else:
            # spoke i belongs to sectors i-1 and i
            prod[sector] *= s
            prod[(sector - 1) % n] *= s
    return prod


def switch_edges(edges, vertex_signs):
    """Switching at vertices: sign(u,v) *= tau_u * tau_v."""
    return [(u, v, s * vertex_signs[u] * vertex_signs[v], kind, sector)
            for u, v, s, kind, sector in edges]


def signed_laplacian(n, edges, sub=2, delete=0):
    """Full signed Laplacian, or reduced with one vertex deleted."""
    N = vertex_count(n, sub)
    keep = [i for i in range(N) if i != delete]
    pos = {v: i for i, v in enumerate(keep)}
    m = len(keep)
    L = [[0] * m for _ in range(m)]
    for u, v, s, _, _ in edges:
        if u in pos:
            L[pos[u]][pos[u]] += 1
        if v in pos:
            L[pos[v]][pos[v]] += 1
        if u in pos and v in pos:
            L[pos[u]][pos[v]] -= s
            L[pos[v]][pos[u]] -= s
    return L


# ------------------------------------------------------- exact linear algebra

def bareiss_det(A):
    A = [row[:] for row in A]
    m = len(A)
    if m == 0:
        return 1
    sign = 1
    prev = 1
    for t in range(m - 1):
        if A[t][t] == 0:
            swap = next((i for i in range(t + 1, m) if A[i][t] != 0), None)
            if swap is None:
                return 0
            A[t], A[swap] = A[swap], A[t]
            sign = -sign
        for i in range(t + 1, m):
            for j in range(t + 1, m):
                A[i][j] = (A[i][j] * A[t][t] - A[i][t] * A[t][j]) // prev
            A[i][t] = 0
        prev = A[t][t]
    return sign * A[m - 1][m - 1]


def factorize(x):
    x = abs(x)
    out = {}
    d = 2
    while d * d <= x:
        while x % d == 0:
            out[d] = out.get(d, 0) + 1
            x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        out[x] = out.get(x, 0) + 1
    return out


def _vp_int(x, p):
    if x == 0:
        return 10 ** 9
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def padic_exponents(A, p, E=None):
    """Exponents of p in the Smith invariant factors of square A.

    Valuation-pivot elimination over Z_(p), carried out modulo p**E
    where E = v_p(det A): every quotient used has non-negative
    valuation, pivot-row/column entries have valuation at least the
    pivot's, so working mod p**E loses nothing below precision E and
    the exponents (which sum to E) come out exact.  Returns a
    non-decreasing list.
    """
    if E is None:
        det = bareiss_det(A)
        if det == 0:
            raise ValueError("singular matrix")
        E = factorize(det).get(p, 0)
    m = len(A)
    if E == 0:
        return [0] * m
    M = p ** E
    A = [[x % M for x in row] for row in A]
    exps = []
    for t in range(m):
        best = None
        for i in range(t, m):
            for j in range(t, m):
                v = _vp_int(A[i][j], p)
                if v < E and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            # remaining block is 0 mod p**E; the leftover exponent
            # E - sum(exps) sits in the last factor(s)
            rest = [0] * (m - t - 1) + [E - sum(exps)]
            exps.extend(rest)
            break
        v, i, j = best
        A[t], A[i] = A[i], A[t]
        for r in A:
            r[t], r[j] = r[j], r[t]
        exps.append(v)
        piv = A[t][t]
        unit = (piv // p ** v) % p ** (E - v)
        inv = pow(unit, -1, p ** (E - v))
        for i in range(t + 1, m):
            if A[i][t]:
                q = ((A[i][t] // p ** v) * inv) % p ** (E - v)
                A[i] = [(a - q * b) % M for a, b in zip(A[i], A[t])]
        for j in range(t + 1, m):
            if A[t][j]:
                q = ((A[t][j] // p ** v) * inv) % p ** (E - v)
                for r in A:
                    r[j] = (r[j] - q * r[t]) % M
    assert sum(exps) == E
    return exps


def smith_invariant_factors(A):
    """All Smith invariant factors (including 1s) of a nonsingular
    integer square matrix, ascending."""
    m = len(A)
    det = bareiss_det(A)
    if det == 0:
        raise ValueError("singular matrix: use rank tools instead")
    factors = [1] * m
    for p, E in factorize(det).items():
        exps = padic_exponents(A, p, E)
        assert all(e is not None for e in exps)
        assert exps == sorted(exps), "p-adic exponents must not decrease"
        for i, e in enumerate(exps):
            factors[i] *= p ** e
    assert all(factors[i] == 1 or factors[i + 1] % factors[i] == 0
               for i in range(m - 1)), "divisibility chain broken"
    prod = 1
    for f in factors:
        prod *= f
    assert prod == abs(det), "factor product != |det|"
    return factors


def nontrivial_factors(A):
    return tuple(f for f in smith_invariant_factors(A) if f != 1)


def snf_slow(A):
    """Textbook Smith normal form; only for cross-checking small cases."""
    A = [row[:] for row in A]
    m, n = len(A), len(A[0])

    def swap_rows(i, j):
        A[i], A[j] = A[j], A[i]

    def swap_cols(i, j):
        for r in A:
            r[i], r[j] = r[j], r[i]

    def add_row(i, j, c):
        if c:
            A[i] = [a + c * b for a, b in zip(A[i], A[j])]

    def add_col(i, j, c):
        if c:
            for r in A:
                r[i] += c * r[j]

    t = 0
    while t < min(m, n):
        while True:
            pos = next(((i, j) for i in range(t, m) for j in range(t, n)
                        if A[i][j] != 0), None)
            if pos is None:
                return [abs(A[i][i]) for i in range(min(m, n))]
            i, j = pos
            swap_rows(t, i)
            swap_cols(t, j)
            changed = True
            while changed:
                changed = False
                for i in range(t + 1, m):
                    if A[i][t] != 0:
                        add_row(i, t, -(A[i][t] // A[t][t]))
                        if A[i][t] != 0:
                            swap_rows(t, i)
                        changed = True
                for j in range(t + 1, n):
                    if A[t][j] != 0:
                        add_col(j, t, -(A[t][j] // A[t][t]))
                        if A[t][j] != 0:
                            swap_cols(t, j)
                        changed = True
            bad = next(((i, j) for i in range(t + 1, m)
                        for j in range(t + 1, n)
                        if A[i][j] % A[t][t] != 0), None)
            if bad is None:
                break
            add_row(t, bad[0], 1)
        t += 1
    return [abs(A[i][i]) for i in range(min(m, n))]


def rank_mod(A, p):
    A = [[x % p for x in row] for row in A]
    m, n = len(A), len(A[0])
    rank = 0
    for col in range(n):
        piv = next((i for i in range(rank, m) if A[i][col] % p != 0), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for i in range(m):
            if i != rank and A[i][col]:
                q = A[i][col]
                A[i] = [(a - q * b) % p for a, b in zip(A[i], A[rank])]
        rank += 1
    return rank


def rank_Q(A):
    A = [[Fraction(x) for x in row] for row in A]
    m, n = len(A), len(A[0])
    rank = 0
    for col in range(n):
        piv = next((i for i in range(rank, m) if A[i][col] != 0), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        piv_val = A[rank][col]
        for i in range(m):
            if i != rank and A[i][col] != 0:
                q = A[i][col] / piv_val
                A[i] = [a - q * b for a, b in zip(A[i], A[rank])]
        rank += 1
    return rank


# ------------------------------------------------------------- closed form

def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def lucas(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def predicted_factors(n, prod, sub=2):
    """Closed form found by the census (see README).

    With L = sub + 1 and m = n(2*sub + 1) reduced vertices, the Smith
    factors are: (m - n) ones, (n - 2) copies of L, then a final pair
    (L*Lucas(n), L*Lucas(n)) when prod = (-1)^(n+1), else
    (L*Fib(n), 5*L*Fib(n)).
    """
    L = sub + 1
    m = n * (2 * sub + 1)
    if prod == (-1) ** (n + 1):
        pair = [L * lucas(n), L * lucas(n)]
    else:
        pair = [L * fib(n), 5 * L * fib(n)]
    return [1] * (m - n) + [L] * (n - 2) + pair


def critical_group_factors(n, edges, sub=2, delete=0):
    return smith_invariant_factors(signed_laplacian(n, edges, sub, delete))


def group_order(n, prod, sub=2):
    L = sub + 1
    if prod == (-1) ** (n + 1):
        return L ** n * lucas(n) ** 2
    return L ** n * 5 * fib(n) ** 2
