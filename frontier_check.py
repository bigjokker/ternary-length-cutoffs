"""Verify the J = c + 2b branch split, the seven exceptions, and the eleven cycle leaves.

Origin: adapted from the earlier J-cutoff frontier checker (`frontier.py`).
Changes: removed hardcoded archive SHA pin and disk file reads; accepts parsed
in-memory trees and explicitly lists and checks all 11 cycle leaves alongside
the 9,854 direct branches and 7 exceptional branches (3 pencils + 4 rays).

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from typing import Any, Dict, List

PENCILS = {
    462: ((1, 1), (7, 7, 10, 10, 1, 2, 4, 1, 4, 2), (10, 11, 15, 15, 2, 3, 6, 1, 6, 3), 1, 25, 37, 38),
    344: ((1, -1), (3, 3, 4, 4, 1, 0, 2, 1, 2, 0), (8, 9, 11, 11, 4, 1, 6, 3, 6, 1), 2, 11, 29, 32),
    492: ((1, -1), (3, 3, 4, 4, 1, 0, 2, 1, 2, 0), (6, 7, 9, 9, 2, 1, 4, 1, 4, 1), 1, 11, 23, 26),
}
RAYS = {
    132: ((1, 1), (10, 17, 21, 23, 4, 2, 1, 6, 4, 9), 57, 2, -72),
    534: ((-1, 1), (43, 48, 69, 71, 20, 29, 4, 22, 7, 36), 169, -2, -588),
    675: ((-1, 1), (47, 52, 77, 79, 20, 31, 4, 22, 7, 38), 187, -2, -756),
    1178: ((-1, 1), (24, 27, 45, 47, 4, 12, 5, 6, 4, 19), 109, 2, -300),
}


def add(a0, b0, k=1):
    return tuple(x + k * y for x, y in zip(a0, b0, strict=True))


def dot(a0, b0):
    return sum(x * y for x, y in zip(a0, b0, strict=True))


def gap(f, r):
    return dot(f, r) - r[2] - 2 * r[1]


def forms(r, s):
    a0, b0, c0, d0, w0, v0, u0, W0, V0, U0 = r
    return (a0, b0, c0, w0, v0, s[0] * u0), (a0, b0, d0, W0, V0, s[1] * U0)


def q(A, p):
    a0, b0, c0, w0, v0, u0 = A
    x, y, z = p
    return a0 * x * x + b0 * y * y + c0 * z * z + w0 * x * y + v0 * x * z + u0 * y * z


def det(A):
    a0, b0, c0, w0, v0, u0 = A
    v4 = 4 * a0 * b0 * c0 + w0 * v0 * u0 - a0 * u0 * u0 - b0 * v0 * v0 - c0 * w0 * w0
    assert a0 > 0 and 4 * a0 * b0 > w0 * w0 and v4 > 0
    return v4


def box(A, L):
    a0, b0, c0, w0, v0, u0 = A
    return [isqrt(L * t // det(A)) for t in (4 * b0 * c0 - u0 * u0, 4 * a0 * c0 - v0 * v0, 4 * a0 * b0 - w0 * w0)]


def ellipsoid(A, L):
    return {p: q(A, p) for p in product(*(range(-k, k + 1) for k in box(A, L))) if q(A, p) <= L}


def minima(A):
    assert 0 < A[0] <= A[1] <= A[2]
    E = ellipsoid(A, A[2])
    for j in (0, 1, 2):
        assert min(t for p, t in E.items() if any(p[j:])) == A[j]
    return list(A[:3])


def inspect_pencil(i, n):
    signs, U, V, h, dx, dy, dz = PENCILS[i]
    native = sorted(tuple(q0) for q0 in n["rays"])
    assert native == sorted((U, add(V, U, -h)))
    gaps = [(gap(f, U), gap(f, V)) for f in n["P"] + n["M"]]
    assert sorted(gaps) == ([(1, 0), (1, 1)] if i == 462 else [(1, 0), (1, 3), (2, 2)])
    A, B = forms(U, signs)
    C0, E0 = forms(V, signs)
    for F in (A, B, C0, E0):
        minima(F)
    assert (A[1], A[0], A[2], A[3], A[5], A[4]) == B
    for j in range(4):
        assert det(add(A, C0, j)) == det(add(B, E0, j))
    net: Counter[Any] = Counter()
    for left, right, sgn in [(A, C0, 1), (B, E0, -1)]:
        pts = ellipsoid(left, dx).keys() | ellipsoid(right, dy).keys()
        for v0 in pts:
            net[q(left, v0), q(right, v0)] += sgn
    nz = {k: v for k, v in net.items() if v}
    assert nz == {(dx, dy): 2, (dx, dz): -2}
    assert dx - U[2] - 2 * U[1] == 1 and dy == V[2] + 2 * V[1] and dy < dz
    assert U[1] >= 3 and V[1] > 0
    for r in (U, V):
        a0, b0, c0 = r[:3]
        p = b0 - a0
        t = c0 - b0
        assert {462: 7 * t == 3 * a0 - 2 * p, 344: 3 * t == a0 - 2 * p, 492: 3 * t == a0}[i]
        assert 16 * p + 11 * t > 3 * a0
    return dict(node=i, kind="pencil", first=[dx, dy], second=[dx, dz])


def inspect_ray(i, n):
    s, r, L, signed, d4 = RAYS[i]
    assert list(map(tuple, n["rays"])) == [r]
    assert all(gap(f, r) > 0 for f in n["P"] + n["M"])
    A, B = forms(r, s)
    assert det(A) - det(B) == d4 and d4
    a0, b0, c0, C0 = r[:4]
    assert c0 < C0 and C0 - c0 == 2 and c0 - b0 > max(Fraction(a0, 3), Fraction(3 * a0 - 2 * (b0 - a0), 7))
    assert 16 * (b0 - a0) + 11 * (c0 - b0) > 3 * a0
    for T in (A, B):
        minima(T)
    x, y = [Counter(ellipsoid(T, L).values()) for T in (A, B)]
    assert {t: x[t] - y[t] for t in x.keys() | y.keys() if x[t] != y[t]} == {L: signed}
    assert L > c0 + 2 * b0 and L <= 3 * c0
    assert (3 * (L - c0) > 7 * b0) == (i == 1178)
    assert (27 * (L - c0) == 64 * b0) == (i == 1178)
    return dict(node=i, kind="ray", first=L, counts=[x[L], y[L]], det_difference_times_4=d4)


def verify_j_frontier(trees: List[Dict[str, Any]]) -> Dict[str, Any]:
    exceptional = {}
    cycle_leaves = []
    ok = no_strict = 0
    for t in trees:
        for n in t["nodes"]:
            if "map" in n:
                continue
            if n.get("cycle"):
                cycle_leaves.append((t["mode"], tuple(t["signs"]), n["id"], len(n["rays"])))
                continue
            R = n["rays"]
            P = n["P"] + n["M"]
            if any(all(gap(f, r) <= 0 for r in R) for f in P):
                ok += 1
                no_strict += not any(all(gap(f, r) < 0 for r in R) for f in P)
                continue
            key = (t["mode"], tuple(t["signs"]), n["id"])
            assert key not in exceptional
            exceptional[key] = n
    needed = {(1, x[0], i) for i, x in PENCILS.items()} | {(2, x[0], i) for i, x in RAYS.items()}
    assert ok == 9854 and no_strict == 1730 and set(exceptional) == needed
    assert len(cycle_leaves) == 11
    assert len({Fraction(r[1], r[0]) for _s, r, *_ in RAYS.values()}) == 4
    records = []
    for k in sorted(needed):
        m, _s, i = k
        records.append((inspect_pencil if m == 1 else inspect_ray)(i, exceptional[k]))
    return {
        "direct_branches": ok,
        "without_strict_profile": no_strict,
        "exceptional_branches": len(records),
        "total_branches": ok + len(records),
        "cycle_leaves": len(cycle_leaves),
        "cycle_ids": [(m, list(s), nid) for m, s, nid, _nr in sorted(cycle_leaves)],
        "exceptions": records,
    }
