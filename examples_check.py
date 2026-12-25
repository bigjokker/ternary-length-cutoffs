"""Literal lower witnesses, equal-volume pencils, infinite families, and two-minimum rules.

Origin: combines and adapts checks from:
  - the three-minimum literal examples script (`examples.py`)
  - the earlier uniform-bound examples script (`prior/T3/examples.py`)
  - the two-minimum supplement verifier (`prior/linear/verify.py`)
No archive JSON files are read. Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from typing import Any, Dict

from core import eq4, eval3, identify

# --- Shared equal-volume generators and literal cases (additive coordinates) ---
U1 = ((7, 7, 10, 1, 2, 4), (7, 7, 10, 1, 4, 2))
U2 = ((3, 3, 4, 1, 0, 2), (3, 3, 4, 1, 2, 0))
V1 = ((3, 4, 5, 1, 1, 2), (3, 4, 5, 0, 2, 1))
V2 = ((5, 6, 7, 3, 1, 4), (5, 6, 7, 2, 4, -1))
V3 = (V1[0], (3, 4, 5, 0, 2, -1))
S_EXC = ((8, 13, 15, 4, 3, 6), (8, 13, 15, 1, 6, -3))
T_EXC = ((5, 11, 14, 1, 1, -5), (5, 11, 15, 2, 3, -6))
FAMILIES = [(U1, V1, (25, 12)), (U2, V2, (11, 18)), (U2, V3, (11, 12))]
CASES = {
    (10, 7, 4, 57): ((10, 17, 21, 4, 2, 1), (10, 17, 23, 6, 4, 9)),
    (6, 5, 2, 35): ((6, 11, 13, 0, 0, 3), (6, 11, 17, 4, 4, -9)),
    (24, 3, 18, 109): ((24, 27, 45, 4, 12, -5), (24, 27, 47, 6, 4, 19)),
}


def reduced(f):
    a, b, c, w, v, u = f
    return (
        0 < a <= b <= c
        and abs(w) <= a
        and abs(v) <= a
        and abs(u) <= b
        and (w * v * u >= 0 or abs(w) + abs(v) + abs(u) <= a + b)
        and eq4(f) > 0
    )


def sphere(f, B):
    a, b, c, w, v, u = f
    assert reduced(f)
    bounds = [isqrt(B * k // eq4(f)) for k in (4 * b * c - u * u, 4 * a * c - v * v, 4 * a * b - w * w)]
    for x in product(*(range(-b0, b0 + 1) for b0 in bounds)):
        if x > (0, 0, 0) and eval3(f, x) <= B:
            yield x


def checks(f, g, B):
    u, v = [Counter(eval3(t, x) for x in sphere(t, B)) for t in (f, g)]
    assert u[B] != v[B]
    pair_cnt = (u[B], v[B])
    del u[B], v[B]
    assert u == v
    return pair_cnt


def _check_pencil(U, V, target):
    for a0, b0 in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        f, g = [tuple(a0 * i + b0 * j for i, j in zip(x, y)) for x, y in zip(U, V)]
        assert reduced(f) and reduced(g) and eq4(f) == eq4(g)
    assert identify([U])
    counts: Counter[Any] = Counter()
    for k in range(2):
        t = 1 - 2 * k
        for x in set(sphere(U[k], target[0])) | set(sphere(V[k], target[1])):
            counts[eval3(U[k], x), eval3(V[k], x)] += t
    terms = {q0: n for q0, n in counts.items() if n}
    assert terms[target] and all(i >= target[0] and j >= target[1] for i, j in terms)
    checks(*V, target[1])
    return terms


def _verify_three_min_examples() -> Dict[str, Any]:
    for q0, (f, g) in CASES.items():
        a0, p, b0, h = q0
        assert h <= 3 * (a0 + p + b0) and f[:3] == (a0, a0 + p, a0 + p + b0) and g[:2] == f[:2] and g[2] >= f[2]
        checks(f, g, h)
    for (U, V, r), drop in zip(FAMILIES, (13, 21, 15), strict=True):
        assert _check_pencil(U, V, r) == {r: 1, (r[0], drop): -1}
    # The extra part -t <= s <= 0 of the second node is spanned by H,V2.
    H = tuple(tuple(x-y for x, y in zip(v, u)) for v, u in zip(V2, U2))
    assert _check_pencil(H, V2, (7, 18)) == {(7, 18): 1, (7, 19): -1}
    # The examples in the text use signed counts, twice the line counts here.
    for f, g, h, x in (
        (*S_EXC, 37, (1, 0)), (*T_EXC, 30, (1, 2)),
        ((6, 11, 13, 0, 0, 3), (6, 11, 17, 4, 4, -9), 35, (2, 0)),
        ((9, 10, 13, 3, 1, 6), (9, 10, 13, 2, 6, -1), 34, (1, 0)),
        ((18, 33, 51, 12, 15, -24), (18, 33, 39, 0, 3, 9), 93, (1, 0)),
        ((6, 9, 10, 6, 4, -4), (6, 9, 9, 4, 5, -3), 25, (0, 1)),
    ):
        assert checks(f, g, h) == x
    assert identify([((18, 33, 51, 12, 15, -24), (18, 33, 51, 12, 9, -30))])
    assert identify([((6, 9, 10, 6, 4, -4), (6, 9, 10, 6, 4, 8))])
    for (f, g), b0 in ((S_EXC, 37), (T_EXC, 30)):
        assert eq4(f) == eq4(g)
        checks(f, g, b0)

    def cycle(a0, p, q0, h):
        b0 = a0 + p
        c0 = b0 + q0
        return [(a0, b0, c0, -h - i * p, -h + i * (p + q0), -h - i * q0) for i in (1, -1)]

    for a0, p, q0, h, b0 in [(39, 3, 3, 21, 135), (39, 1, 1, 20, 136), (23, 1, 3, 12, 78), (16, 3, 1, 9, 56)]:
        f, g = cycle(a0, p, q0, h)
        assert eq4(f) - eq4(g) == 2 * p * q0 * (p + q0)
        checks(f, g, b0)

    for n in (8, 13, 101):
        P = (n - 1, n, n, n - 3, n - 2, n - 1)
        Q = (n - 1, n, n, n - 2, n - 2, -1)
        R = (n - 1, n, n + 1, n - 1, 1, 1 - n)
        assert checks(P, Q, 3 * n - 4) == checks(P, R, 3 * n - 4)

    return {"literal_cases": len(CASES), "pencils": len(FAMILIES), "exceptions": 2, "cycle_witnesses": 4, "triples": 3}


# --- Earlier uniform-bound families (subtractive coordinates r,s,t converted via minus) ---
def _verify_uniform_families() -> Dict[str, Any]:
    def norm(q0, x, y, z):
        a0, b0, c0, r, s, t = q0
        return a0 * x * x + b0 * y * y + c0 * z * z - r * x * y - s * x * z - t * y * z

    def four_det(q0):
        a0, b0, c0, r, s, t = q0
        return 4 * a0 * b0 * c0 - a0 * t * t - b0 * s * s - c0 * r * r - r * s * t

    def box(q0, T):
        a0, b0, c0, r, s, t = q0
        d0 = four_det(q0)
        assert a0 > 0 and 4 * a0 * b0 - r * r > 0 and d0 > 0
        return [isqrt((T * z) // d0) for z in (4 * b0 * c0 - t * t, 4 * a0 * c0 - s * s, 4 * a0 * b0 - r * r)]

    def hist(q0, T):
        b0 = box(q0, T)
        A: Counter[int] = Counter()
        m = [None, None, None]
        for v in product(*(range(-i, i + 1) for i in b0)):
            t = norm(q0, *v)
            if t > T:
                continue
            A[t] += 1
            for i, z in enumerate(v):
                if z and (m[i] is None or t < m[i]):
                    m[i] = t
        assert all(t == m[i] if t <= T else m[i] is None for i, t in enumerate(q0[:3]))
        return A

    def diff_sub(X, Y, E, sg):
        A = hist(X, E)
        B = hist(Y, E)
        a0 = A.pop(E, 0)
        b0 = B.pop(E, 0)
        assert A == B and (a0 - b0) * sg > 0
        return a0, b0

    def model(a0, p, q0, h):
        b0, c0 = a0 + p, a0 + p + q0
        return [(a0, b0, c0, h + s * p, h - s * (p + q0), h + s * q0) for s in (1, -1)]

    qs = (2, 2, 2, 1, 1, 1)
    x, y = model(39, 1, 1, 20)
    t_map: Dict[int, Any] = {}
    for v in product(range(-2, 3), repeat=3):
        if not any(v) or next(k for k in v if k) < 0:
            continue
        h = norm(qs, *v)
        if h > 7:
            continue
        for j, g in enumerate([x, y]):
            t_map.setdefault(h, [[], []])[j].append(norm(g, *v) - 20 * h)
    t_map = {h: [sorted(g) for g in a0] for h, a0 in t_map.items()}
    assert t_map == {
        2: [[-1, 0, 1]] * 2,
        3: [[-2, 0, 0, 2]] * 2,
        5: [[-2, 0, 2]] * 2,
        7: [[-2, -2, -2, -2, 4, 4], [-4, -4, 2, 2, 2, 2]],
    }
    for n in (20, 21, 52, 101, 1000, 10 ** 9):
        x, y = model(2 * n - 1, 1, 1, n)
        assert four_det(x) - four_det(y) == 4
        assert diff_sub(x, y, 7 * n - 4, -1) == (0, 4)
    for m in (33, 34, 50, 100, 1001, 10 ** 9):
        x = (m, m + 3, m + 8, 10, 1, 12)
        y = (m, m + 3, m + 8, 4, 15, 2)
        assert four_det(x) == four_det(y) == 4 * m * (m + 3) * (m + 8) - 245 * m - 923
        assert diff_sub(x, y, 3 * m - 12, 1) == (2, 0)

    C: Counter[str] = Counter()
    for a0 in range(1, 31):
        for p, q0 in product(range(7), repeat=2):
            r = p + q0
            b0 = a0 + p
            c0 = b0 + q0
            for h in range(r, min(a0 - r, (a0 + b0) // 3) + 1):
                x, y = model(a0, p, q0, h)
                assert four_det(x) - four_det(y) == 2 * p * q0 * r
                if not p or not q0:
                    assert hist(x, 4 * c0) == hist(y, 4 * c0)
                    C["ties"] += 1
                    continue
                E = 5 * a0 - r - 2 * h
                F0 = 3 * a0 + h - q0
                B0 = 6 * a0 + 2 * p - 5 * h
                u0 = min(E, F0, B0)
                assert (u0 > 3 * c0) == (3 * p + 4 * q0 < h and 5 * h < 3 * a0 - p - 3 * q0)
                diff_sub(x, y, u0, -1)
                C["distinct"] += 1
                if u0 > 3 * c0:
                    assert u0 == min(F0, B0) and 6 * u0 <= 19 * a0 + 7 * b0 - 5 * c0
                    C["beyond_three"] += 1
                    C["equality_in_refinement"] += 6 * u0 == 19 * a0 + 7 * b0 - 5 * c0
                if u0 == 3 * c0:
                    C["exact_three"] += 1
    assert C["equality_in_refinement"] and C["exact_three"]
    return {"no_vol_samples": 6, "eq_vol_samples": 6, "cycle_grid": dict(C)}


# --- Two-minimum supplement checks (additive coordinates) ---
def _verify_two_min_rules() -> Dict[str, Any]:
    def mul(n, h, p):
        return tuple(n * v + w for v, w in zip(h, p))

    def pos(f):
        a0, b0, _c, w0, _v, _u = f
        return a0 > 0 and 4 * a0 * b0 > w0 * w0 and eq4(f) > 0

    def box(f, T):
        assert pos(f)
        a0, b0, c0, w0, v0, u0 = f
        return [isqrt(t * T // eq4(f)) for t in (4 * b0 * c0 - u0 * u0, 4 * a0 * c0 - v0 * v0, 4 * a0 * b0 - w0 * w0)]

    def half(b0):
        return (v for v in product(*(range(-r, r + 1) for r in b0)) if v > (0, 0, 0))

    families = [
        [
            ((1, 1, 1, 1, 1, 1), (-1, 0, 0, -3, -2, -1)),
            ((1, 1, 1, 1, 1, 0), (-1, 0, 0, -2, -2, -1)),
            ((1, 1, 1, 1, 0, -1), (-1, 0, 1, -1, 1, 1)),
        ],
        [
            ((1, 1, 2, 0, 1, 1), (-1, 0, -3, 0, -2, -3)),
            ((1, 1, 2, 0, 1, 1), (-1, 0, -2, -2, -3, -1)),
            ((1, 1, 2, 0, 1, 1), (-1, 0, -2, -2, -2, -2)),
        ],
    ]
    for idx in (0, 1):
        M = 3 + idx
        u0 = 4 + 2 * idx
        for j, (h, p) in enumerate(families[idx]):
            assert pos(mul(2, h, p)) and (M + 1) * (8 - 2) > 8 * M - u0
            b0 = box(h, M)
            assert max(b0) <= 2
            cost: Dict[int, Any] = {m: [] for m in range(1, M + 1)}
            for r in half(b0):
                if eval3(h, r) <= M:
                    cost[eval3(h, r)].append((eval3(p, r), r))
            R = {m: sorted(x for x, _v in entries) for m, entries in cost.items()}
            if not idx:
                assert R[1] == [-1, 0, 0, 1, 1, 2] and R[2] == [-1, 1, 3]
                assert [x for x in R[3] if x <= -4] == ([-4] if j == 0 else [])
                assert [x for x in R[3] if x == -3] == [1, 2, 0][j] * [-3]
            else:
                assert R[1] == [-1, 0] and R[2] == [-3, -2, -1, -1, 0, 1] and not R[3]
                assert [x for x in R[4] if x <= -6] == (2 - j) * [-6]
            for m, D in cost.items():
                for x, v in D:
                    i = max(k for k, r in enumerate(v) if r)
                    assert m >= h[i] and 8 * m + x >= 8 * h[i] + p[i]
                    if m < M:
                        assert 8 * m + x < 8 * M - u0
            for n in range(4):
                d0 = eq4(mul(n, h, p))
                if not idx:
                    assert d0 == 2 * n ** 3 + 3 * n ** 2 - 5 * n - 5 + 2 * j
                else:
                    assert d0 == 6 * n ** 3 - 9 * n ** 2 - 7 * n + 9 + (0, 3 * n - 6, 3 * n - 5)[j]
            for n in (8, 13, 101):
                f = mul(n, h, p)
                T = M * n - u0
                L = Counter(eval3(f, v) for v in half(box(f, T)) if eval3(f, v) <= T)
                P = Counter(m * n + x for m in R for x in R[m] if m * n + x <= T)
                assert P == L
                assert P[T] == ([1, 0, 0] if idx == 0 else [2, 1, 0])[j]

    common = [(1, 0, 1), (1, 1, 3)]
    vol = common + [(4, 3, 11)]
    force = vol + [(26, 23, 78), (45, 27, 109)]

    def verts(H):
        s = set()
        for (x, y, z), (p, q0, r) in combinations(H, 2):
            d0 = x * q0 - p * y
            if not d0:
                continue
            a0, b0 = F(z * q0 - r * y, d0), F(x * r - p * z, d0)
            if all(a0 * i + b0 * j >= k for i, j, k in H):
                s.add((a0, b0))
        return sorted(s)

    v = verts(vol)
    u_pts = verts(force)
    assert v == [(1, F(7, 3)), (2, 1)]
    assert u_pts == [(1, F(64, 27)), (F(10, 9), F(59, 27)), (F(19, 14), F(13, 7)), (3, 0)]
    pencils = [(10, 7, 25), (15, 11, 37), (4, 3, 11), (11, 9, 29), (9, 7, 23)]
    singles = [(21, 17, 57), (69, 48, 169), (77, 52, 187), (45, 27, 109)]
    for pts, tests in [(v, pencils), (u_pts, pencils + singles)]:
        for a0, b0 in pts:
            for c0, m, n in tests:
                assert c0 >= m > 0 and a0 * c0 + b0 * m >= n
    for n in (1, 2, 11):
        a0, b0, c0, p, t, h = 23 * n - 1, 23 * n, 26 * n, 1, 3 * n, 12 * n
        assert p == b0 - a0 and t == c0 - b0
        assert p + t <= h and h + p + t <= a0 and 3 * h <= a0 + b0
        assert 3 * p + 2 * t < h and 5 * h < 3 * a0 - p - t
        assert min(3 * a0 + h - t, 6 * a0 + 2 * p - 5 * h) == 78 * n - 4 < 3 * c0
    return {
        "vol_vertices": [list(map(str, p)) for p in v],
        "force_3c_vertices": [list(map(str, p)) for p in u_pts],
    }


def verify_all_examples() -> Dict[str, Any]:
    return {
        "three_min": _verify_three_min_examples(),
        "uniform_families": _verify_uniform_families(),
        "two_min_rules": _verify_two_min_rules(),
    }
