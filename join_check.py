"""Reference-join verification in both orientations for closed and open K-regions.

Origin: adapted from the earlier join verifier (`join.py`).
Changes: accepts in-memory regions (no disk archive reads), adds explicit
orientation-split accounting (`det = +1` vs `det = -1` in the unimodular basis
list) and verifies both reference sides (0 and 1) of every valid region.

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter
from typing import Any, Dict, List

from core import (
    E,
    bases3,
    cut,
    det3,
    dot,
    eval3,
    identify,
    orthant,
    pair,
    rank,
    sumv,
    test,
    transform,
)


def lincomb(v, R):
    assert len(v) == len(R)
    return tuple(dot(v, h) for h in zip(*R))


class Side:
    def __init__(self, fam, i):
        self.i = i
        self.key = fam["label"] + ":" + str(i)
        self.s = tuple(fam["signs"])
        self.R = [tuple(r) for r in fam["rays"]]
        self.H = fam["strict"]
        self.A = [pair(r, self.s)[i] for r in self.R]
        self.B = [pair(r, self.s)[1 - i] for r in self.R]

    def valid(self):
        return test(self.R, self.H)

    def faces(self, bases=None):
        assert all(f[0] <= f[1] <= f[2] for f in self.A)
        full = tuple(range(len(self.A)))
        memo = {}
        basis_list = bases3() if bases is None else bases
        for T in basis_list:
            left = full
            for h, v in enumerate(T):
                if not left:
                    break
                key = (h, v, left)
                if key not in memo:
                    z = [eval3(self.A[i], v) - self.A[i][h] for i in left]
                    assert min(z) >= 0
                    sub = tuple(j for t, j in zip(z, left) if t == 0)
                    memo[key] = sub if test([self.R[i] for i in sub], self.H) else ()
                left = memo[key]
            if left:
                yield T, left


def intersects(x, y, T, I, audit=None):
    n = len(I)
    source = [transform(x.A[i], T) for i in I]
    target = y.A
    equations = [u + tuple(-a for a in v) for u, v in zip(zip(*source), zip(*target))]
    R = cut(orthant(n + len(target)), eq=equations)
    if not R:
        return None
    project = lambda r: (lincomb(r[:n], [x.R[i] for i in I]), lincomb(r[n:], y.R))
    A, B = project(sumv(R))
    if not test([A], x.H) or not test([B], y.H):
        return None
    Q = []
    for r in R:
        a, b = project(r)
        u = pair(a, x.s)
        v = pair(b, y.s)
        assert transform(u[x.i], T) == v[y.i]
        Q.append((u[1 - x.i], v[1 - y.i]))
    # A cycle sector may have more generating rays than its dimension.
    # Measure the image in the two form-coordinate spaces, not the space
    # of coefficients used to represent a point by nonnegative sums.
    if audit is not None:
        image = [project(r) for r in R]
        dim = rank([u + v for u, v in image])
        dim_source = rank([x.R[i] for i in I])
        assert dim == rank([u for u, _ in image]) <= dim_source
        audit["smaller"] += dim < dim_source
        audit["ray"] += dim == 1
        audit["redundant"] += rank(R) > n
        audit["needed"] += all(s.key[0] != "2" or s.i == 0 for s in (x, y))
        audit["opposite_roles"] += x.i != y.i
        pairs = [pair(u, x.s) for u, _ in image]
        uniform = identify(pairs) is not None
        at_sum = identify([pair(A, x.s)]) is not None
        assert uniform == at_sum
        assert uniform or x.i == y.i
        if x.key == y.key and tuple(T) == tuple(E):
            assert not uniform
            audit["same"] += 1
        else:
            audit["overlap" if uniform else "different_at_sum"] += 1
    W = identify(Q)
    return Q, W


def solve_join(data: List[Dict[str, Any]], allow_distinct: bool = False, include_both_sides: bool = True, bases=None, details=False) -> Dict[str, Any]:
    basis_list = bases3() if bases is None else bases
    side_indices = (0, 1) if include_both_sides else (0,)
    S = [Side(z, i) for z in data for i in side_indices]
    S = [s for s in S if s.valid()]
    t: Counter[str] = Counter(sides=len(S))
    n_det_pos = sum(1 for T in basis_list if det3(T) == 1)
    n_det_neg = sum(1 for T in basis_list if det3(T) == -1)
    audit = Counter() if details else None
    hits = []
    for x in S:
        for T, I in x.faces(bases=basis_list):
            t["faces"] += 1
            for y in S:
                t["comparisons"] += 1
                res = intersects(x, y, T, I, audit)
                if not res:
                    continue
                Q, W = res
                t["hits"] += 1
                t["distinct" if W is None else "identity" if W == E else "map"] += 1
                if W is None and not allow_distinct:
                    raise ValueError(f"Unmapped partner pair: {(x.key, y.key, T, Q)}")
                hits.append((x.key, y.key, T, sorted(Q), W))
    return {
        "counts": dict(t),
        "details": dict(audit or {}),
        "basis_count": len(basis_list),
        "basis_det_pos": n_det_pos,
        "basis_det_neg": n_det_neg,
        "hits": hits,
    }
