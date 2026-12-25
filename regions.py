"""Separate tree traversal and extraction of closed and open K-regions.

Origin: adapted from the earlier three-minimum region extractor (`front.py`).
Changes: removed hardcoded archive digest pin and disk archive comparisons;
accepts in-memory tree objects (with explicit input-binding digest tracking),
optionally checks roots against the independent starting-cone verifier, and
uses strict error checking on every node, link, line, and leaf.

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter
from itertools import product
from typing import Any, Dict, List, Optional, Tuple

from core import (
    basis,
    column,
    cut,
    det3,
    minus,
    orthant,
    pair,
    plus,
    rank,
    sumv,
    test,
    transform,
)

e = basis(10)
a, b, c, d, w, v, u, W, V, U = e
K = sumv((a, b, c))


def start(mode, s):
    side = [minus(b, a), minus(c, b), minus(d, c)]
    for J, H, I, sign in [(w, v, u, s[0]), (W, V, U, s[1])]:
        side.extend((minus(a, J), minus(a, H), minus(b, I)))
        if sign < 0:
            side.append(minus(plus(a, b), sumv((J, H, I))))
    if mode == 0:
        eq = [minus(c, d), minus(w, W)]
    elif mode == 1:
        eq = [minus(c, d)]
        side.extend((minus(w, W), minus(plus(a, b), c)))
    elif mode == 2:
        eq = [minus(plus(c, W), plus(a, b))]
        side.append(minus(W, w))
    else:
        raise ValueError(f"Invalid mode: {mode}")
    return cut(orthant(10), eq, side)


def line_key(A, L, H):
    t = sum(A)
    assert t > 0

    def shift(Lv):
        q = -(sum(Lv) // (2 * t))
        return (
            tuple(L0 + 2 * q * a0 for L0, a0 in zip(Lv, A)),
            tuple(H0 + q * (L0 + q * a0) for H0, L0, a0 in zip(H, Lv, A)),
        )

    return min(shift(L), shift([-y for y in L]))


def profiles(row, R, s):
    R = tuple(R)
    A = tuple(x[0] for x in R)
    B = [pair(r, s) for r in R]
    cache: Dict[Any, List[List[Tuple[Any, Any]]]] = {}
    for side in range(2):
        F = [v0[side] for v0 in B]
        for z in range(3):
            for y in (range(1, 4) if z == 0 else range(-4, 5)):
                L = tuple(y * f[3] + z * f[4] for f in F)
                H = tuple(f[1] * y * y + f[2] * z * z + f[5] * y * z for f in F)
                ky = line_key(A, L, H)
                if ky not in cache:
                    cache[ky] = [[], []]
                cache[ky][side].append((L, H))
    P, M = ([column(R, f) for f in row[i]] for i in ("P", "M"))
    all0 = P + M
    assert all0 and len(set(all0)) == len(all0), "Empty or duplicate minimal profiles"

    def above(t0, g0):
        return all(i >= j for i, j in zip(t0, g0))

    if any(r[4] != r[7] for r in R):
        assert all(r[2] <= 2 * r[1] for r in R), "Thin-lattice bound c <= 2b failed"
    signed: Counter[Any] = Counter()
    for left, right in cache.values():
        h = min(len(left), len(right))
        for pool, sign in ((left, 1), (right, -1)):
            for L, H in pool[h:]:
                assert all(abs(i) <= 6 * a0 for i, a0 in zip(L, A)), "Linear coefficient exceeds 6a"
                for x in range(-5, 6):
                    t0 = tuple(r + x * (l + x * a0) for r, l, a0 in zip(H, L, A))
                    signed[t0] += sign
                    if abs(x) == 5:
                        assert any(above(t0, q0) for q0 in all0), "Window endpoint not dominated"
    for t0 in P:
        assert signed[t0] > 0, "Supplied positive profile not positive"
    for t0 in M:
        assert signed[t0] < 0, "Supplied negative profile not negative"
    for t0, k in signed.items():
        if k:
            assert any(above(t0, q0) for q0 in (P if k > 0 else M)), "Nonzero profile undominated"
    for G in (tuple(3 * r[2] for r in R), tuple(r[2] + 3 * r[1] for r in R)):
        assert any(above(G, q0) for q0 in all0), "3c or c+3b bound failed"


def cycle(R, s):
    assert s == (-1, -1), f"Cycle leaf with invalid signs: {s}"
    for r in R:
        x, y, z, t0, l, m, n, L, M, N = r
        assert t0 == z and (l + L) == (m + M) == (n + N)
        assert (l - L, n - N, m - M) == (2 * (y - x), 2 * (z - y), 2 * (x - z))
        assert 2 * (z - x) <= l + L <= 2 * (2 * x - z) and 3 * (l + L) <= 2 * (x + y)
    p = minus(b, a)
    q = minus(c, b)
    h2 = plus(w, W)
    return [
        p,
        q,
        minus(h2, tuple(4 * x for x in plus(p, q))),
        tuple(2 * x - 3 * y - 2 * z - h for x, y, z, h in zip(a, p, q, h2)),
        tuple(6 * x - 2 * z - 5 * h for x, z, h in zip(a, q, h2)),
    ]


def visit(top, stats, output, verify, threshold=K, weak=False, denom=1, expected_root=None):
    L = top["nodes"]
    s = tuple(top["signs"])
    m = top["mode"]
    ident = lambda j: str(m) + "".join("+" if h > 0 else "-" for h in s) + "." + str(j)
    root_cone = start(m, s)
    if expected_root is not None:
        assert sorted(root_cone) == expected_root, f"Root mismatch vs independent starts on {ident(0)}"
    received = {0: root_cone}
    todo = [0]

    def keep(R, tags, name, kind):
        G = cut(R, ge=tags)
        if weak:
            tags = tags[: 3 if kind == "cycle" else 1]
        if not test(G, tags):
            return
        if weak:
            stats["potential " + str(rank(G))] += 1
        if weak and identify_safe(G, s):
            stats["identified"] += 1
            return
        # These three properties are proved at K. The damage suite also
        # constructs a different region at a/2+b+c to exhibit a triple.
        if threshold == K and denom == 1:
            if kind == "ordinary":
                assert len(G) == rank(G)
            assert all(r[3] <= r[0] + r[1] for r in G)
            assert not identify_safe([sumv(G)], s)
        stats[kind + " regions"] += 1
        stats[kind + " dimension " + str(rank(G))] += 1
        assert all(v0[2] <= v0[0] + v0[1] for v0 in G)
        output.append(dict(label=name, signs=s, kind=kind, rays=sorted(G), strict=tags))

    while todo:
        j = todo.pop()
        R = received[j]
        row = L[j]
        assert row["id"] == j and len(R) == len(row["rays"]) and set(R) == set(
            map(tuple, row["rays"])
        ), ident(j)
        assert any(r[0] for r in R), f"No a>0 ray at {ident(j)}"
        stats["nodes"] += 1
        assert all(len(r) == 10 and all(type(v) is int for v in r) for r in row["rays"])
        if "map" in row:
            i, *T = row["map"]
            assert i in (0, 1) and len(T) == 3 and all(len(trow) == 3 for trow in T)
            assert all(type(v) is int for col in T for v in col)
            assert abs(det3(T)) == 1, f"Non-unimodular map at {ident(j)}"
            for v0 in R:
                Z = pair(v0, s)
                assert transform(Z[i], T) == Z[1 - i], f"Isometry map failed at {ident(j)}"
            stats["iso"] += 1
        elif row.get("cycle"):
            tags = cycle(R, s)
            stats["cycle"] += 1
            keep(R, [a] + tags, ident(j), "cycle")
        else:
            assert all(len(z) == 10 and all(type(v) is int for v in z) for z in row["P"] + row["M"])
            if verify:
                profiles(row, R, s)
            stats["branch"] += 1
            P, M = ([tuple(v0) for v0 in row[i]] for i in ("P", "M"))
            F = P + M
            deltas = [minus(tuple(denom * z for z in f), threshold) for f in F]
            if all(max(column(R, x)) >= int(not weak) for x in deltas):
                stats["no single"] += 1
                keep(R, [a] + deltas, ident(j), "ordinary")
            links = set()
            for i, l in enumerate(P):
                for k, r in enumerate(M):
                    stats["pairs"] += 1
                    B = cut(R, eq=[minus(l, r)], ge=[minus(z, l) for z in F if z != l and z != r])
                    if not any(g[0] for g in B):
                        continue
                    label = str(i) + "," + str(k)
                    h = row["links"][label]
                    assert h in range(len(L)) and h != j and any(column(R, minus(l, r)))
                    stats["children"] += 1
                    links.add(label)
                    if h not in received:
                        received[h] = B
                        todo.append(h)
                    else:
                        assert set(B) == set(received[h])
            assert set(row["links"]) == links, f"Link set mismatch at {ident(j)}"
    assert len(received) == len(L), f"Unreached nodes in {ident(0)}: {len(L) - len(received)}"
    if "stats" in top:
        expected_stats = top["stats"]
        for k in ("nodes", "iso", "cycle", "branches", "edges"):
            if k in expected_stats:
                actual_k = {"branches": "branch", "edges": "children"}.get(k, k)
                assert stats[actual_k] >= expected_stats[k]


def identify_safe(G, s):
    from core import identify

    return identify([pair(r, s) for r in G])


def extract_regions(
    trees: List[Dict[str, Any]],
    verify_lines: bool = True,
    weak: bool = False,
    expected_starts: Optional[Dict[Tuple[int, int, int], List[Tuple[int, ...]]]] = None,
    threshold=K,
    denom: int = 1,
) -> Dict[str, Any]:
    expected_keys = set(product(range(3), (-1, 1), (-1, 1))) - {(0, -1, 1)}
    assert len(trees) == 11 and {(x["mode"], *x["signs"]) for x in trees} == expected_keys
    stats: Counter[str] = Counter()
    output: List[Dict[str, Any]] = []
    for top in trees:
        key = (top["mode"], top["signs"][0], top["signs"][1])
        exp_root = expected_starts[key] if expected_starts is not None else None
        per_tree: Counter[str] = Counter()
        visit(
            top,
            per_tree,
            output,
            verify_lines,
            threshold=threshold,
            weak=weak,
            denom=denom,
            expected_root=exp_root,
        )
        if "stats" in top:
            es = top["stats"]
            assert (
                per_tree["nodes"],
                per_tree["branch"],
                per_tree["pairs"],
                per_tree["children"],
                per_tree["iso"],
                per_tree["cycle"],
            ) == (
                es.get("nodes", 0),
                es.get("branches", 0),
                es.get("pairs", 0),
                es.get("edges", 0),
                es.get("iso", 0),
                es.get("cycle", 0),
            ), f"Tree stats mismatch on {key}"
        stats.update(per_tree)
    return {"counts": dict(stats), "pairs": sorted(output, key=lambda t: t["label"])}
