"""Benchmark tables for normconn-lab.  Run: python3 -m benchmarks.bench"""

import itertools
import random
import time
from fractions import Fraction
from math import exp, sqrt

from normconn.core import (
    barbell, census, cheeger, circulant, compare_ng_max, complement, complete,
    complete_bipartite, complete_multipartite, complete_split, cycle,
    degrees, disjoint_union, edge_count, empty, fiedler, friendship,
    graph_from_mask, hypercube, is_connected, is_regular, jacobi_eigenvalues,
    kab_plus_isolated, kab_plus_isolated_lambda2, lambda2, lambda_max,
    matched_split, ng_pair, normalized_laplacian_float, pairs, path,
    petersen, random_graph, star, two_cliques,
)


def fmt(x, digits=6):
    return f"{x:.{digits}f}"


def extremal(rows, key, maximize=False):
    best = (max if maximize else min)(rows, key=key)
    val = key(best)
    count = sum(1 for r in rows if abs(key(r) - val) < 1e-9)
    # gap to the next distinct value (float census certification margin)
    others = sorted({round(key(r), 9) for r in rows if abs(key(r) - val) > 1e-9})
    if maximize:
        gap = val - others[-1] if others else float("nan")
    else:
        gap = others[0] - val if others else float("nan")
    return best, val, count, gap


def table1_census():
    print("== Table 1: labeled census, Nordhaus-Gaddum extrema ==")
    print("n  minmax  #argmin  gap  minsum  both-conn minmax  #argmin  "
          "both minsum  maxmin  maxsum  frac-both-conn")
    store = {}
    for n in range(3, 7):
        rows = census(n)
        store[n] = rows
        b, v, c, gap = extremal(rows, lambda r: max(r["lam"], r["lam_comp"]))
        _, vs, _, _ = extremal(rows, lambda r: r["lam"] + r["lam_comp"])
        both = [r for r in rows if r["connected"] and r["comp_connected"]]
        if both:
            _, vb, cb, _ = extremal(both, lambda r: max(r["lam"], r["lam_comp"]))
            _, vbs, _, _ = extremal(both, lambda r: r["lam"] + r["lam_comp"])
            both_txt = f"{fmt(vb)}  {cb}  {fmt(vbs)}"
        else:
            both_txt = "none  -  -"
        _, vmaxmin, _, _ = extremal(rows, lambda r: min(r["lam"], r["lam_comp"]),
                                    maximize=True)
        _, vmaxsum, _, _ = extremal(rows, lambda r: r["lam"] + r["lam_comp"],
                                    maximize=True)
        g = graph_from_mask(n, b["mask"])
        print(f"{n}  {fmt(v)}  {c}  {gap:.2e}  {fmt(vs)}  {both_txt}  "
              f"{fmt(vmaxmin)}  {fmt(vmaxsum)}  {len(both)/len(rows):.4f}  "
              f"argmin-degrees={sorted(degrees(g))} edges={b['edges']}")
        # exact certification: best vs a runner-up with distinct float value
        runner = min((r for r in rows
                      if max(r["lam"], r["lam_comp"]) > v + 1e-9),
                     key=lambda r: max(r["lam"], r["lam_comp"]), default=None)
        if runner is not None:
            sign = compare_ng_max(g, graph_from_mask(n, runner["mask"]))
            print(f"   exact compare minmax vs runner-up: sign={sign} "
                  f"(runner-up float {fmt(max(runner['lam'], runner['lam_comp']))})")
    return store


def table2_kab_isolated():
    print("\n== Table 2: K_{a,b} + isolated vertex (exact quotient formula) ==")
    print("n  best (a,b)  max-lambda2  n*max  2/(n-1)")
    for n in [5, 6, 7, 8, 10, 14, 20, 30, 40, 60, 100]:
        best = min(((kab_plus_isolated_lambda2(a, n - 1 - a), a)
                    for a in range(1, n - 1)))
        v, a = best
        print(f"{n}  ({a},{n-1-a})  {fmt(v)}  {n*v:.4f}  {2/(n-1):.6f}")
    # variants at moderate n, float Jacobi
    print("variants (float): n  Kab+c-isolated  Kab+Kc  tripartite+isolated")
    for n in [13, 21]:
        best1 = min(max(ng_pair(disjoint_union(complete_bipartite(a, b),
                                               empty(n - a - b))))
                    for a in range(1, n) for b in range(1, n - a))
        best2 = min(max(ng_pair(disjoint_union(complete_bipartite(a, b),
                                               complete(n - a - b))))
                    for a in range(1, n) for b in range(1, n - a))
        best3 = min(max(ng_pair(disjoint_union(
            complete_multipartite([a, b, n - a - b - 1]), empty(1))))
            for a in range(1, n) for b in range(1, n - a) if n - a - b - 1 >= 1)
        print(f"{n}  {fmt(best1)}  {fmt(best2)}  {fmt(best3)}")


def table3_families():
    print("\n== Table 3: structured families, max(lambda2, lambda2-comp) ==")
    for n in [10, 20, 40]:
        fams = [
            ("path", path(n)), ("cycle", cycle(n)), ("star", star(n)),
            ("barbell", barbell(n // 2, n - n // 2)),
            ("two-cliques", two_cliques(n // 2, n - n // 2)),
            ("K-half-half", complete_bipartite(n // 2, n - n // 2)),
            ("complete-split", complete_split(n // 2, n)),
            ("matched-split", matched_split(n // 2, n - n // 2)),
            ("circulant-1-2", circulant(n, [1, 2])),
            ("Kab+iso", kab_plus_isolated((n - 1) // 2, n - 1 - (n - 1) // 2)),
        ]
        if n % 2 == 1:
            fams.append(("friendship", friendship((n - 1) // 2)))
        rng = random.Random(42)
        rand_vals = [max(ng_pair(random_graph(n, 0.5, rng))) for _ in range(10)]
        print(f"n={n}: " + "  ".join(
            f"{name}={max(ng_pair(g)):.4f}" for name, g in fams)
            + f"  random-p.5 mean={sum(rand_vals)/len(rand_vals):.4f} "
              f"min={min(rand_vals):.4f}")


def local_search_both_connected(n, seed, iters=600):
    rng = random.Random(seed)
    while True:
        g = random_graph(n, 0.5, rng)
        if is_connected(g) and is_connected(complement(g)):
            break

    def obj(g):
        if not is_connected(g) or not is_connected(complement(g)):
            return 9.0
        a, b = ng_pair(g)
        return max(a, b)

    cur = obj(g)
    best = (cur, g)
    all_pairs = pairs(n)
    for it in range(iters):
        i, j = all_pairs[rng.randrange(len(all_pairs))]
        adj = list(g)
        adj[i] ^= 1 << j
        adj[j] ^= 1 << i
        g2 = tuple(adj)
        v = obj(g2)
        temp = 0.02 * (1 - it / iters)
        if v < cur or rng.random() < exp(-(v - cur) / max(temp, 1e-9)):
            g, cur = g2, v
            if v < best[0]:
                best = (v, g)
    return best


def table4_both_connected_search(store):
    print("\n== Table 4: both-connected minmax (census n<=6, annealing above) ==")
    for n in range(4, 7):
        both = [r for r in store[n] if r["connected"] and r["comp_connected"]]
        b, v, c, _ = extremal(both, lambda r: max(r["lam"], r["lam_comp"]))
        g = graph_from_mask(n, b["mask"])
        print(f"n={n} census {fmt(v)} count={c} degrees={sorted(degrees(g))} "
              f"pair=({fmt(b['lam'])},{fmt(b['lam_comp'])})")
    for n in [8, 10, 12, 14]:
        results = [local_search_both_connected(n, seed) for seed in range(2)]
        v, g = min(results, key=lambda t: t[0])
        a, b = ng_pair(g)
        print(f"n={n} anneal best {fmt(v)} edges={edge_count(g)} "
              f"degrees={sorted(degrees(g))} pair=({fmt(a)},{fmt(b)}) "
              f"(2 restarts, heuristic only)")


def table5_regular_identity(store):
    print("\n== Table 5: regular-graph complement identity ==")
    print("lambda2(comp) = (n - k*lambda_max(G))/(n-1-k) for k-regular G")
    worst = 0.0
    checked = 0
    for n in range(4, 7):
        for r in store[n]:
            g = graph_from_mask(n, r["mask"])
            if not is_regular(g) or not is_connected(g):
                continue
            k = degrees(g)[0]
            if k == 0 or k == n - 1:
                continue
            rhs = (n - k * lambda_max(g)) / (n - 1 - k)
            worst = max(worst, abs(lambda2(complement(g)) - rhs))
            checked += 1
    print(f"census regular connected n<=6: {checked} graphs, max error {worst:.2e}")
    for name, g in [("Petersen", petersen()), ("Q3", hypercube(3)),
                    ("C9", cycle(9)), ("circulant-11[1,3]", circulant(11, [1, 3]))]:
        n = len(g)
        k = degrees(g)[0]
        print(f"{name}: lambda2={fmt(lambda2(g))} lambda2-comp="
              f"{fmt(lambda2(complement(g)))} lambda-max={fmt(lambda_max(g))}")


def table6_cheeger(store):
    print("\n== Table 6: Cheeger bounds h^2/2 <= lambda2 <= 2h, census n=6 ==")
    rows = store[6]
    lo_ratio = []   # lambda2 / (h^2/2), >= 1
    hi_ratio = []   # lambda2 / (2h), <= 1
    violations = 0
    for r in rows:
        if not r["connected"]:
            continue
        g = graph_from_mask(6, r["mask"])
        h = float(cheeger(g))
        lam = r["lam"]
        if h == 0:
            continue
        if lam < h * h / 2 - 1e-9 or lam > 2 * h + 1e-9:
            violations += 1
        lo_ratio.append(lam / (h * h / 2))
        hi_ratio.append(lam / (2 * h))
    lo_ratio.sort()
    hi_ratio.sort()
    m = len(lo_ratio)
    print(f"connected graphs {m}, violations {violations}")
    print(f"lambda2/(h^2/2): min {lo_ratio[0]:.4f} median {lo_ratio[m//2]:.4f} "
          f"max {lo_ratio[-1]:.4f}")
    print(f"lambda2/(2h):    min {hi_ratio[0]:.4f} median {hi_ratio[m//2]:.4f} "
          f"max {hi_ratio[-1]:.4f}")


def table7_edge_profile(store):
    print("\n== Table 7: min possible max-lambda2 by edge count, n=6 ==")
    rows = store[6]
    for m in range(16):
        sel = [r for r in rows if r["edges"] == m]
        if not sel:
            continue
        v = min(max(r["lam"], r["lam_comp"]) for r in sel)
        print(f"edges={m:2d} graphs={len(sel):5d} minmax={fmt(v)}")


def table8_distribution(store):
    print("\n== Table 8: distribution / correlation, census n=6 ==")
    rows = store[6]
    xs = [r["lam"] for r in rows]
    ys = [r["lam_comp"] for r in rows]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / len(xs)
    vx = sum((x - mx) ** 2 for x in xs) / len(xs)
    vy = sum((y - my) ** 2 for y in ys) / len(ys)
    print(f"mean lambda2 {mx:.4f} (complement same by symmetry), "
          f"corr(lambda2, lambda2-comp) {cov / sqrt(vx * vy):.4f}")
    for thresh in [0.4, 0.5, 0.6, 0.8, 1.0]:
        frac = sum(1 for r in rows if max(r["lam"], r["lam_comp"]) < thresh) / len(rows)
        print(f"frac max-lambda2 < {thresh}: {frac:.4f}")
    classes = {
        "both connected": [r for r in rows if r["connected"] and r["comp_connected"]],
        "exactly one connected": [r for r in rows if r["connected"] != r["comp_connected"]],
        "neither": [r for r in rows if not r["connected"] and not r["comp_connected"]],
    }
    for name, sel in classes.items():
        if sel:
            v = min(max(r["lam"], r["lam_comp"]) for r in sel)
            print(f"{name}: {len(sel)} graphs, minmax {fmt(v)}")


def table9_random_scaling():
    print("\n== Table 9: random graphs G(n,p), mean max-lambda2 (3 trials) ==")
    for n in [20, 40, 60]:
        line = []
        for p in [0.1, 0.3, 0.5, 0.7, 0.9]:
            rng = random.Random(1234 + n)
            vals = [max(ng_pair(random_graph(n, p, rng))) for _ in range(3)]
            line.append(f"p={p}: {sum(vals)/len(vals):.4f}")
        print(f"n={n}: " + "  ".join(line))


def table10_ablations(store):
    print("\n== Table 10: ablations ==")
    # unnormalized Fiedler value census
    for n in range(4, 7):
        best = None
        for mask in range(1 << (n * (n - 1) // 2)):
            g = graph_from_mask(n, mask)
            v = max(fiedler(g), fiedler(complement(g)))
            if best is None or v < best[0]:
                best = (v, mask)
        g = graph_from_mask(n, best[1])
        print(f"unnormalized Fiedler minmax n={n}: {fmt(best[0])} "
              f"degrees={sorted(degrees(g))} edges={edge_count(g)}")
    # isolated-vertex convention: diagonal 1 instead of 0
    rows = store[6]
    changed = 0
    alt_best = None
    for r in rows:
        g = graph_from_mask(6, r["mask"])
        alt = jacobi_eigenvalues(normalized_laplacian_float(g, 1.0))[1]
        alt_c = jacobi_eigenvalues(
            normalized_laplacian_float(complement(g), 1.0))[1]
        if abs(alt - r["lam"]) > 1e-9:
            changed += 1
        v = max(alt, alt_c)
        if alt_best is None or v < alt_best:
            alt_best = v
    print(f"isolated-diag=1 convention n=6: lambda2 changed for {changed}/"
          f"{len(rows)} graphs, minmax becomes {fmt(alt_best)}")
    # self-complementary (isomorphic to complement) graphs, n=5
    def canonical(g):
        n = len(g)
        best = None
        for perm in itertools.permutations(range(n)):
            adj = [0] * n
            for i in range(n):
                for j in range(n):
                    if g[perm[i]] >> perm[j] & 1:
                        adj[i] |= 1 << j
            t = tuple(adj)
            if best is None or t < best:
                best = t
        return best

    selfcomp = []
    for mask in range(1 << 10):
        g = graph_from_mask(5, mask)
        if canonical(g) == canonical(complement(g)):
            selfcomp.append(g)
    vals = [max(ng_pair(g)) for g in selfcomp]
    print(f"self-complementary labeled n=5: {len(selfcomp)} graphs, "
          f"max-lambda2 range [{min(vals):.6f}, {max(vals):.6f}] "
          f"(C5 gives {(5 - sqrt(5)) / 4:.6f})")


def main():
    start = time.time()
    store = table1_census()
    table2_kab_isolated()
    table3_families()
    table4_both_connected_search(store)
    table5_regular_identity(store)
    table6_cheeger(store)
    table7_edge_profile(store)
    table8_distribution(store)
    table9_random_scaling()
    table10_ablations(store)
    print(f"\ntotal {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
