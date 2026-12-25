"""Nordhaus-Gaddum problems for the normalized algebraic connectivity.

A graph on n vertices is a tuple of n adjacency bitmasks (no loops, symmetric).
lambda_2(G) is the second smallest eigenvalue of the normalized Laplacian
L = I - D^{-1/2} A D^{-1/2}, with the Chung convention that an isolated
vertex contributes a zero row.  Hence lambda_2(G) = 0 iff G is disconnected
(n >= 2), and 0 <= lambda_2 <= 2.

Exact arithmetic: on the non-isolated vertices L is similar to I - D^{-1} A,
a rational matrix, so the characteristic polynomial of L has rational
coefficients.  We compute it exactly with the Faddeev-LeVerrier algorithm
over Fraction and isolate lambda_2 by Sturm bisection, which certifies
comparisons between algebraic values without floating point.
"""

from fractions import Fraction
from math import isqrt, sqrt
import random

# ---------------------------------------------------------------- graphs

def pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def graph_from_edges(n, edges):
    adj = [0] * n
    for i, j in edges:
        if i == j:
            raise ValueError("loop")
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def graph_from_mask(n, mask):
    """Labeled graph: bit t of mask is the t-th pair in lexicographic order."""
    adj = [0] * n
    for t, (i, j) in enumerate(pairs(n)):
        if mask >> t & 1:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return tuple(adj)


def mask_of(adj):
    n = len(adj)
    mask = 0
    for t, (i, j) in enumerate(pairs(n)):
        if adj[i] >> j & 1:
            mask |= 1 << t
    return mask


def complement(adj):
    n = len(adj)
    full = (1 << n) - 1
    return tuple(full ^ adj[i] ^ (1 << i) for i in range(n))


def degrees(adj):
    return tuple(bin(a).count("1") for a in adj)


def edge_count(adj):
    return sum(degrees(adj)) // 2


def components(adj):
    n = len(adj)
    seen = 0
    comps = []
    for s in range(n):
        if seen >> s & 1:
            continue
        comp = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if comp >> v & 1:
                continue
            comp |= 1 << v
            stack.extend(u for u in range(n) if adj[v] >> u & 1)
        seen |= comp
        comps.append(comp)
    return comps


def is_connected(adj):
    return len(components(adj)) == 1


def is_regular(adj):
    d = degrees(adj)
    return len(set(d)) == 1


def is_bipartite(adj):
    n = len(adj)
    color = [-1] * n
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            for u in range(n):
                if adj[v] >> u & 1:
                    if color[u] < 0:
                        color[u] = color[v] ^ 1
                        stack.append(u)
                    elif color[u] == color[v]:
                        return False
    return True


def edge_list(adj):
    n = len(adj)
    return [(i, j) for i, j in pairs(n) if adj[i] >> j & 1]


# ---------------------------------------------------------------- families

def path(n):
    return graph_from_edges(n, [(i, i + 1) for i in range(n - 1)])


def cycle(n):
    return graph_from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def star(n):
    return graph_from_edges(n, [(0, i) for i in range(1, n)])


def complete(n):
    return graph_from_edges(n, pairs(n))


def empty(n):
    return tuple([0] * n)


def complete_bipartite(a, b):
    return graph_from_edges(a + b, [(i, a + j) for i in range(a) for j in range(b)])


def complete_multipartite(parts):
    n = sum(parts)
    owner = []
    for idx, size in enumerate(parts):
        owner.extend([idx] * size)
    return graph_from_edges(
        n, [(i, j) for i, j in pairs(n) if owner[i] != owner[j]])


def two_cliques(a, b):
    return graph_from_edges(a + b, pairs(a) + [(a + i, a + j) for i, j in pairs(b)])


def circulant(n, jumps):
    edges = set()
    for i in range(n):
        for s in jumps:
            j = (i + s) % n
            if i != j:
                edges.add((min(i, j), max(i, j)))
    return graph_from_edges(n, sorted(edges))


def petersen():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return graph_from_edges(10, edges)


def friendship(k):
    """k triangles sharing one vertex; n = 2k+1."""
    edges = []
    for t in range(k):
        a, b = 1 + 2 * t, 2 + 2 * t
        edges += [(0, a), (0, b), (a, b)]
    return graph_from_edges(2 * k + 1, edges)


def complete_split(k, n):
    """Clique of size k joined completely to an independent set of size n-k."""
    edges = pairs(k) + [(i, j) for i in range(k) for j in range(k, n)]
    return graph_from_edges(n, edges)


def matched_split(k, m):
    """Clique of size k, independent set of size m, joined only by a matching
    (vertex k+t matched to clique vertex t mod k).  n = k + m."""
    edges = pairs(k) + [(t % k, k + t) for t in range(m)]
    return graph_from_edges(k + m, edges)


def barbell(a, b):
    """Cliques of sizes a and b joined by a single bridge edge."""
    edges = pairs(a) + [(a + i, a + j) for i, j in pairs(b)] + [(a - 1, a)]
    return graph_from_edges(a + b, edges)


def hypercube(d):
    n = 1 << d
    return graph_from_edges(
        n, [(i, i ^ (1 << t)) for i in range(n) for t in range(d) if i < i ^ (1 << t)])


def grid(a, b):
    def v(i, j):
        return i * b + j
    edges = []
    for i in range(a):
        for j in range(b):
            if i + 1 < a:
                edges.append((v(i, j), v(i + 1, j)))
            if j + 1 < b:
                edges.append((v(i, j), v(i, j + 1)))
    return graph_from_edges(a * b, edges)


def random_graph(n, p, rng):
    return graph_from_edges(n, [(i, j) for i, j in pairs(n) if rng.random() < p])


# ---------------------------------------------------------------- spectra (float)

def jacobi_eigenvalues(mat, tol=1e-13, max_sweeps=100):
    """Eigenvalues of a symmetric float matrix by cyclic Jacobi rotations."""
    n = len(mat)
    a = [row[:] for row in mat]
    for _ in range(max_sweeps):
        off = sqrt(sum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j))
        if off < tol:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-300:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if theta >= 0 else -1) / (abs(theta) + sqrt(theta * theta + 1))
                c = 1 / sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
    return sorted(a[i][i] for i in range(n))


def normalized_laplacian_float(adj, isolated_diag=0.0):
    n = len(adj)
    d = degrees(adj)
    mat = [[0.0] * n for _ in range(n)]
    for i in range(n):
        if d[i] == 0:
            mat[i][i] = isolated_diag
            continue
        mat[i][i] = 1.0
        for j in range(n):
            if adj[i] >> j & 1:
                mat[i][j] = -1.0 / sqrt(d[i] * d[j])
    return mat


def spectrum(adj):
    return jacobi_eigenvalues(normalized_laplacian_float(adj))


def lambda2(adj):
    """Float lambda_2; exact 0.0 when disconnected."""
    if len(adj) < 2 or not is_connected(adj):
        return 0.0
    return spectrum(adj)[1]


def lambda_max(adj):
    return spectrum(adj)[-1]


def fiedler(adj):
    """Second smallest eigenvalue of the unnormalized Laplacian D - A."""
    n = len(adj)
    if n < 2 or not is_connected(adj):
        return 0.0
    d = degrees(adj)
    mat = [[0.0] * n for _ in range(n)]
    for i in range(n):
        mat[i][i] = float(d[i])
        for j in range(n):
            if adj[i] >> j & 1:
                mat[i][j] = -1.0
    return jacobi_eigenvalues(mat)[1]


def ng_pair(adj):
    """(lambda_2(G), lambda_2(complement)) as floats."""
    return lambda2(adj), lambda2(complement(adj))


# ---------------------------------------------------------------- exact polynomials
# Polynomials are coefficient lists, lowest degree first, over Fraction.

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_eval(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_deriv(p):
    return poly_trim([i * p[i] for i in range(1, len(p))] or [Fraction(0)])


def poly_divmod(a, b):
    a = poly_trim(a[:])
    b = poly_trim(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        coeff = a[-1] / b[-1]
        pos = len(a) - len(b)
        q[pos] = coeff
        for i in range(len(b)):
            a[pos + i] -= coeff * b[i]
        a = poly_trim(a)
    return poly_trim(q), a


def poly_gcd(a, b):
    a, b = poly_trim(a), poly_trim(b)
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a[-1] != 0:
        a = [c / a[-1] for c in a]
    return a


def charpoly_fraction_matrix(mat):
    """det(xI - M) by Faddeev-LeVerrier; M is a list of lists of Fraction."""
    n = len(mat)
    # coefficients c[0..n] of x^n + c1 x^{n-1} + ... ; build descending then flip
    coeffs = [Fraction(1)]
    mk = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        # M_k = M (M_{k-1} + c_{k-1} I)
        shifted = [[mk[i][j] + (coeffs[-1] if i == j else Fraction(0))
                    for j in range(n)] for i in range(n)]
        mk = [[sum(mat[i][t] * shifted[t][j] for t in range(n))
               for j in range(n)] for i in range(n)]
        trace = sum(mk[i][i] for i in range(n))
        coeffs.append(-trace / k)
    return list(reversed(coeffs))


def charpoly_normalized_laplacian(adj):
    """Exact characteristic polynomial of L (Chung isolated convention)."""
    n = len(adj)
    d = degrees(adj)
    keep = [i for i in range(n) if d[i] > 0]
    isolated = n - len(keep)
    if not keep:
        return [Fraction(0)] * n + [Fraction(1)]
    # P = D^{-1} A on kept vertices; L similar to I - P there.
    pos = {v: i for i, v in enumerate(keep)}
    m = len(keep)
    mat = [[Fraction(0)] * m for _ in range(m)]
    for v in keep:
        for u in range(n):
            if adj[v] >> u & 1:
                mat[pos[v]][pos[u]] = Fraction(1, d[v])
    p_p = charpoly_fraction_matrix(mat)          # det(tI - P), low -> high
    # det(xI - (I - P)) = (-1)^m det((1-x)I - P) = (-1)^m p_p(1-x)
    # expand p_p(1-x) by binomials
    out = [Fraction(0)] * (m + 1)
    for power, coeff in enumerate(p_p):
        # coeff * (1-x)^power
        row = [Fraction(1)]
        for _ in range(power):
            row = [row[0]] + [row[i] + row[i - 1] for i in range(1, len(row))] + [row[-1]]
        for i, c in enumerate(row):
            out[i] += coeff * c * (-1) ** i
    if m % 2:
        out = [-c for c in out]
    # isolated vertices contribute a factor x each
    return [Fraction(0)] * isolated + out


def sturm_sequence(p):
    seq = [poly_trim(p), poly_deriv(p)]
    while True:
        _, r = poly_divmod(seq[-2], seq[-1])
        r = poly_trim([-c for c in r])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(r)
        if len(r) == 1:
            break
    return seq


def _sign_changes(seq, x):
    signs = []
    for p in seq:
        v = poly_eval(p, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def count_distinct_roots_in(p, lo, hi):
    """Number of distinct real roots of p in (lo, hi], exact via Sturm."""
    seq = sturm_sequence(p)
    return _sign_changes(seq, lo) - _sign_changes(seq, hi)


def isolate_lambda2(adj, width=Fraction(1, 10 ** 12)):
    """Rational interval (lo, hi) with hi-lo <= width containing lambda_2.

    Exact (0, 0) when disconnected.  For connected G, 0 is a simple root of
    the characteristic polynomial and lambda_2 is its second distinct root.
    """
    if len(adj) < 2 or not is_connected(adj):
        return Fraction(0), Fraction(0)
    p = charpoly_normalized_laplacian(adj)
    seq = sturm_sequence(p)
    lo, hi = Fraction(0), Fraction(2)
    # invariant: no positive root in (0, lo], at least one in (0, hi];
    # lambda_2 is the first positive root (0 is simple for connected G)
    base = _sign_changes(seq, Fraction(0))
    while hi - lo > width:
        mid = (lo + hi) / 2
        if base - _sign_changes(seq, mid) >= 1:
            hi = mid
        else:
            lo = mid
    return lo, hi


def compare_lambda2(adj_a, adj_b):
    """Exact sign of lambda_2(a) - lambda_2(b): -1, 0 or 1."""
    conn_a, conn_b = is_connected(adj_a), is_connected(adj_b)
    if not conn_a and not conn_b:
        return 0
    if not conn_a:
        return -1
    if not conn_b:
        return 1
    pa = charpoly_normalized_laplacian(adj_a)
    pb = charpoly_normalized_laplacian(adj_b)
    if pa == pb:
        return 0
    width = Fraction(1, 10 ** 6)
    for _ in range(60):
        lo_a, hi_a = isolate_lambda2(adj_a, width)
        lo_b, hi_b = isolate_lambda2(adj_b, width)
        if hi_a < lo_b:
            return -1
        if hi_b < lo_a:
            return 1
        # overlapping: equality iff the gcd has a root in the overlap
        g = poly_gcd(pa, pb)
        if len(g) > 1:
            lo, hi = max(lo_a, lo_b), min(hi_a, hi_b)
            if lo <= hi and count_distinct_roots_in(g, lo - width, hi) >= 1 \
                    and width < Fraction(1, 10 ** 9):
                # shrink further to be sure the common root is lambda_2 itself
                if hi - lo < Fraction(1, 10 ** 10):
                    return 0
        width /= 1000
    raise ArithmeticError("lambda_2 comparison did not resolve")


# ---------------------------------------------------------------- Cheeger

def cheeger(adj):
    """Exact normalized Cheeger constant h(G) as a Fraction (connected G)."""
    n = len(adj)
    d = degrees(adj)
    total_vol = sum(d)
    best = None
    for s in range(1, (1 << n) - 1):
        vol = sum(d[i] for i in range(n) if s >> i & 1)
        if vol == 0 or vol > total_vol - vol:
            continue
        cut = sum(1 for i in range(n) if s >> i & 1
                   for j in range(n) if not (s >> j & 1) and adj[i] >> j & 1)
        val = Fraction(cut, vol)
        if best is None or val < best:
            best = val
    return best


# ---------------------------------------------------------------- census

def census(n):
    """All labeled graphs on n vertices with float lambda_2 of G and complement.

    Returns a list of dicts, one per mask, using the cache that lambda_2 of a
    mask and of its complement mask are the same computation swapped.
    """
    total_pairs = n * (n - 1) // 2
    full = (1 << total_pairs) - 1
    lam = {}
    rows = []
    for mask in range(1 << total_pairs):
        if mask not in lam:
            lam[mask] = lambda2(graph_from_mask(n, mask))
        comp = full ^ mask
        if comp not in lam:
            lam[comp] = lambda2(graph_from_mask(n, comp))
        adj = graph_from_mask(n, mask)
        rows.append({
            "mask": mask,
            "edges": bin(mask).count("1"),
            "lam": lam[mask],
            "lam_comp": lam[comp],
            "connected": is_connected(adj),
            "comp_connected": is_connected(complement(adj)),
        })
    return rows


def disjoint_union(*graphs):
    n = sum(len(g) for g in graphs)
    adj = [0] * n
    offset = 0
    for g in graphs:
        for i, a in enumerate(g):
            adj[offset + i] = a << offset
        offset += len(g)
    return tuple(adj)


def kab_plus_isolated(a, b):
    """Complete bipartite K_{a,b} plus one isolated vertex (disconnected)."""
    return disjoint_union(complete_bipartite(a, b), empty(1))


def kab_plus_isolated_lambda2(a, b):
    """Exact lambda_2 of the complement of K_{a,b} + isolated vertex.

    The complement is the join of K_1 with K_a + K_b.  Within-part zero-sum
    subspaces give eigenvalues 1 + 1/a and 1 + 1/b; the 3-dimensional
    equitable quotient gives 0 and the two roots of
        x^2 - (1 + 1/a + 1/b) x + (1/a + 1/b + 1/(ab) - 2/(a+b)) = 0,
    whose smaller root is lambda_2.  For a = b = m it equals 1/m exactly.
    """
    s = 1 / a + 1 / b
    const = s + 1 / (a * b) - 2 / (a + b)
    disc = (1 + s) ** 2 - 4 * const
    return ((1 + s) - sqrt(disc)) / 2


def ng_max_side(adj):
    """The graph (adj or its complement) attaining max lambda_2, exactly."""
    comp = complement(adj)
    return adj if compare_lambda2(adj, comp) >= 0 else comp


def compare_ng_max(adj_a, adj_b):
    """Exact sign of max-lambda_2(a) - max-lambda_2(b)."""
    return compare_lambda2(ng_max_side(adj_a), ng_max_side(adj_b))
