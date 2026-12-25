"""Equal-volume faces, coefficient-region vertices, and open-endpoint boundary checks.

Origin: adapted from the earlier linear-criteria verifier (`criteria.py`).
Changes: accepts in-memory open regions and tree objects instead of reading disk
archives; checks exact vertex counts (1, 2, 3, 10) for the four coefficient
regions and exact cycle-boundary tight vertices.

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from typing import Any, Dict, List

from core import basis, column, cut, dot, eq4, identify, minus, orthant, pair, plus, primitive, rank, sumv, test, trim
from examples_check import U1, U2, V1, V2, V3, S_EXC, T_EXC


def _key(s, m, j):
    return str(m) + "".join("+" if t > 0 else "-" for t in s) + "." + str(j)


def _vals(R):
    a0, b0, c0, _d, _w, _v, _u, _h, _y, _z = R
    return a0, b0 - a0, c0 - b0


def first_cycles():
    A, P, Q, H0 = basis(4)
    e0 = (5, -1, -1, -2)
    f0 = (3, 0, -1, 1)
    g0 = (6, 2, 0, -5)
    FF = [e0, f0, g0]
    LL = (3, 2, 1, 0)
    rules = [A, P, Q] + [minus(y, LL) for y in FF]
    R = cut(orthant(4), ge=rules)
    return R, FF, (3, 3, 3, 0)


def zero_faces(G, sg, tags):
    def val(z):
        x, y = pair(z, sg)
        return eq4(x) - eq4(y)

    A = list(G)
    sections = {}
    zeros = []
    for idx in combinations_with_replacement(range(len(A)), 3):
        p, q, r = [A[i] for i in idx]
        n = (
            val(sumv((p, q, r)))
            - val(plus(p, q))
            - val(plus(q, r))
            - val(plus(p, r))
            + val(p)
            + val(q)
            + val(r)
        )
        if n:
            sections[idx] = 1 if n > 0 else -1
    assert len(set(sections.values())) <= 1
    for k in range(len(A), 0, -1):
        for I in combinations(range(len(A)), k):
            if any(set(t) <= set(I) for t in sections):
                continue
            if any(set(I) <= set(u) for u in zeros):
                continue
            R = {A[i]: G[A[i]] for i in I}
            if not test(R, tags):
                continue
            zeros.append(I)
            yield dict(R)


BASIC = [(1, 0, 0, 3), (0, 1, 0, 2), (0, 0, 1, 1)]
VOLUME = (3, 0, 1, 11)
H_ROWS = [(10, 7, 4, 57), (6, 5, 2, 35), (24, 3, 18, 109)]
W_ROWS = [(23, 0, 3, 78), (16, 3, 0, 57)]
TESTS = {
    "two": BASIC,
    "one": BASIC[1:] + [(2, 0, 0, 7), H_ROWS[0]],
    "volume": BASIC + [VOLUME],
    "three": BASIC + [VOLUME] + W_ROWS + H_ROWS,
}


@lru_cache(None)
def vertices(name):
    R = cut(orthant(4), ge=[(a0, b0, c0, -d0) for a0, b0, c0, d0 in TESTS[name]])
    assert {r for r in R if not r[3]} == set(basis(4)[:3])
    return sorted(r for r in R if r[3])


def _ordinary(open_pairs, trees):
    where = {_key(t["signs"], t["mode"], n["id"]): n for t in trees for n in t["nodes"]}
    for g in open_pairs:
        if g["kind"] != "ordinary":
            continue
        tag = g["label"]
        s = g["signs"]
        F = g["strict"]
        row = where[tag]
        X = sorted(tuple(z) for z in row["P"] + row["M"])
        rays = list(map(tuple, g["rays"]))
        d0 = len(rays)
        assert rank(rays) == d0, (tag, d0, rank(rays))
        G = {r: (2 ** d0 - 1) ^ (1 << j) for j, r in enumerate(rays)}
        yield tag, s, G, F, X


def _sl(r, x, t):
    return dot(_vals(r), t[:3]) - t[3] * dot(x, r)


def verify_criteria(open_pairs: List[Dict[str, Any]], trees: List[Dict[str, Any]]) -> Dict[str, Any]:
    C: Counter[str] = Counter()
    eq = defaultdict(set)
    tight: Counter[str] = Counter()
    vols = set()
    signs = Counter()
    frequencies = Counter()
    vert_counts = {name: len(vertices(name)) for name in TESTS}
    assert vert_counts == {"two": 1, "volume": 2, "one": 3, "three": 10}, vert_counts

    for tag, s, G, F, X in _ordinary(open_pairs, trees):
        # zero_faces checks the common sign of all nonzero coefficients.
        a, b = pair(sumv(G), s)
        signs[(eq4(a) > eq4(b)) - (eq4(a) < eq4(b))] += 1
        L = [(G, "one"), (G, "three")]
        for R in zero_faces(G, s, F):
            C["vol"] += 1
            if identify([pair(r, s) for r in R]):
                C["iso"] += 1
            else:
                C["vol " + tag] += 1
                L.append((R, "volume"))
                key = frozenset(pair(r, s) for r in R)
                vols.add(key)
                frequencies[key] += 1
        for R, name in L:
            for x in X:
                M = cut(R, ge=[minus(y, x) for y in X])
                if not M:
                    continue
                C["cells " + name] += 1
                for t in vertices(name):
                    assert min(_sl(r, x, t) for r in M) >= 0, (tag, name, t)
                    W0 = {r for r in M if not _sl(r, x, t)}
                    if not test(W0, F):
                        continue
                    if identify([pair(r, s) for r in W0]):
                        continue
                    # Each equality face must project to ONE witness ray.
                    # Merely testing the union could allow their mixtures.
                    image = {primitive(_vals(r) + (dot(x, r),)) for r in W0}
                    assert len(image) == 1, (tag, name, image)
                    eq[name, tag].update(image)

    targets = list(map(frozenset, [(U1, V1), (U2, V2), (U2, V3), (S_EXC,), (T_EXC,), (V1,), (V3,)]))
    assert set(targets) == vols
    assert [frequencies[k] for k in targets] == [1, 1, 1, 1, 3, 2, 2]
    assert signs == {-1: 158, 1: 1, 0: 11}
    assert (C["vol"], C["iso"]) == (31, 20)
    assert C["cells one"] == C["cells three"] == 250, dict(C)

    all_eq = defaultdict(set)
    for (name, _tag), rr in eq.items():
        all_eq[name].update(rr)
    assert dict(all_eq) == {"one": set(H_ROWS[:2]), "three": set(H_ROWS)}

    R, forms_c, h_c = first_cycles()
    tight_cycle_verts = set()
    for x in forms_c:
        S = cut(R, ge=[minus(y, x) for y in forms_c])
        for name, M in [("one", S), ("three", trim(S, minus(h_c, x)))]:
            for t in vertices(name):
                U0 = minus(tuple(t[:3]) + (0,), tuple(t[3] * j for j in x))
                assert min(column(M, U0)) >= 0
                W0 = [r for r in M if dot(r, U0) == 0]
                if W0 and all(sumv(W0)[:3]):
                    assert name == "three" and all(dot(z, t[:3]) == z[3] * t[3] for z in W_ROWS)
                    assert all(dot(h_c, r) == dot(x, r) for r in W0)
                    tight[name] += 1
                    tight_cycle_verts.add(t)
    assert tight == {"three": 4}
    assert sorted(tight_cycle_verts) == [(3, 3, 3, 1), (90, 71, 64, 29)], sorted(tight_cycle_verts)

    return {
        "vertex_counts": vert_counts,
        "volume_faces_total": C["vol"],
        "volume_faces_isometric": C["iso"],
        "volume_faces_noniso": C["vol"] - C["iso"],
        "distinct_noniso_volume_sets": len(vols),
        "branch_minimum_cones_one": C["cells one"],
        "branch_minimum_cones_three": C["cells three"],
        "branch_minimum_cones_volume": C["cells volume"],
        "cycle_tight_three": tight["three"],
        "cycle_tight_vertices": [list(t) for t in sorted(tight_cycle_verts)],
    }
