"""Regenerate the eleven ternary search trees from scratch in memory.

Origin: adapted from the earlier ternary tree generator (`classify.py`).
Changes: removed file writes and digest comparison against an archive; returns
the generated tree structure, counts, and canonical bytes for input binding.
Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from math import gcd
from typing import Any, Dict, List, Tuple

N = 10
UNIT = tuple(tuple(int(i == j) for i in range(N)) for j in range(N))
a, b, c, C, w, v, u, W, V, U = UNIT


def lin(*ps):
    return tuple(map(sum, zip(*ps, strict=True)))


def mul(k, x):
    return tuple(k * i for i in x)


def diff(x, y):
    return tuple(i - j for i, j in zip(x, y, strict=True))


def dot(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


def le(x, y):
    return all(i <= j for i, j in zip(x, y, strict=True))


def heights(x, R):
    return tuple(dot(x, r) for r in R)


def mix(x, y, xx, yy):
    assert xx > 0 and yy < 0
    z = tuple(xx * bi - yy * ai for ai, bi in zip(x, y, strict=True))
    d = gcd(*z)
    return tuple(j // d for j in z)


def cone():
    return tuple((x, 2 ** N - 1 - 2 ** j) for j, x in enumerate(UNIT))


def clip(B, l, eq=False):
    P = []
    M = []
    Z = []
    for x, F in B:
        h = dot(x, l)
        if h > 0:
            P.append((x, F, h))
        elif h < 0:
            M.append((x, F, h))
        else:
            Z.append((x, F))
    if not M and not eq:
        return B
    if not M or not P:
        return tuple(Z) if any(x[0] for x, _F in Z) else ()
    bit = 1 << max(F.bit_length() for _, F in B)
    R = [(x, F | bit) for x, F in Z]
    if not eq:
        R.extend((x, F) for x, F, _ in P)
    for x, F, xx in P:
        for y, G, yy in M:
            H = F & G
            if any((J & H) == H and z != x and z != y for z, J in B):
                continue
            R.append((mix(x, y, xx, yy), H | bit))
    if not any(x[0] for x, _ in R):
        return ()
    assert len(set(x for x, _ in R)) == len(R)
    return tuple(R)


def start(s, t, mode):
    # Coordinate order: (a, b, c, C, w, v, u, W, V, U); u and U are unsigned.
    B = cone()
    H = [
        diff(b, a),
        diff(c, b),
        diff(C, c),
        diff(a, w),
        diff(a, v),
        diff(b, u),
        diff(a, W),
        diff(a, V),
        diff(b, U),
    ]
    if s < 0:
        H.append(diff(lin(a, b), lin(w, v, u)))
    if t < 0:
        H.append(diff(lin(a, b), lin(W, V, U)))
    for h in H:
        B = clip(B, h)
    if mode == 0:
        B = clip(B, diff(c, C), True)
        B = clip(B, diff(w, W), True)
    elif mode == 1:
        B = clip(B, diff(c, C), True)
        B = clip(B, diff(w, W))
        B = clip(B, diff(lin(a, b), c))
    else:
        assert mode == 2
        B = clip(B, diff(lin(c, W), lin(a, b)), True)
        B = clip(B, diff(W, w))
    return B


def triple(x, side, sg):
    i, j, k = x
    l = (i * j, i * k, sg * j * k)
    return (i * i, j * j, 0, k * k, 0, 0, 0, *l) if side else (i * i, j * j, k * k, 0, *l, 0, 0, 0)


def det(x, y, z):
    a0, b0, c0 = x
    d0, e0, f0 = y
    g0, h0, i0 = z
    return a0 * (e0 * i0 - f0 * h0) + b0 * (f0 * g0 - d0 * i0) + c0 * (d0 * h0 - e0 * g0)


def equal_map(R, sg, r0):
    if any(v0[2] != v0[3] for v0 in R):
        return None
    for q in range(2):
        def ok(x, y, z):
            X = (x, y, z)
            for i, j, h in ((0, 1, 4), (0, 2, 5), (1, 2, 6)):
                s0 = triple(lin(X[i], X[j]), q, sg[q])
                f0 = lin(UNIT[i], UNIT[j], mul(sg[1 - q] if h == 6 else 1, UNIT[h + 3 * (1 - q)]))
                if any(dot(r, s0) != dot(r, f0) for r in R):
                    return False
            return True

        L = [[], [], []]
        for x in product(range(-2, 3), repeat=3):
            if not any(x):
                continue
            l = triple(x, q, sg[q])
            t0 = dot(r0, l)
            if t0 > r0[2]:
                continue
            for j in range(3):
                if j == 0 and next(h for h in x if h) < 0:
                    continue
                if t0 == r0[j] and all(dot(r, l) == r[j] for r in R):
                    L[j].append(x)
        for x, y, z in product(*L):
            if abs(det(x, y, z)) == 1 and ok(x, y, z):
                return (q, x, y, z)
    return None


def front(items):
    A = []
    for z in sorted(items, key=sum):
        if not any(le(w0, z) for w0 in A):
            A.append(z)
    return A


def remaining(R, sg, r0, k=5):
    dest = defaultdict(lambda: [[], []])
    for side in (0, 1):
        for z in (0, 1, 2):
            for y in (range(-4, 5) if z else range(1, 4)):
                L = triple((0, y, z), side, sg[side])
                M = diff(triple((1, y, z), side, sg[side]), lin(L, a))
                h = -dot(r0, M) // (2 * r0[0])
                key = min(
                    (
                        heights(lin(L, mul(i, M), mul(i * i, a)), R),
                        heights(mul(t0, lin(M, mul(2 * i, a))), R),
                    )
                    for i in (h, h + 1)
                    for t0 in (-1, 1)
                )
                dest[key][side].append((side, y, z, L, M))
    alive = []
    for X, Y in dest.values():
        h = min(len(X), len(Y))
        alive += X[h:] + Y[h:]
    A = Counter()
    theta = {}
    ends = []
    for side, y, z, L, M in alive:
        for i in range(-k, k + 1):
            form = lin(mul(i * i, a), mul(i, M), L)
            h = heights(form, R)
            A[h] += (-1) ** side
            theta[h] = form
            if abs(i) == k:
                ends.append((h, form))
    P = front(h for h in A if A[h] > 0)
    M = front(h for h in A if A[h] < 0)
    return P, M, theta, ends, len(alive)


def cycle(theta, rays):
    if theta != (-1, -1):
        return False
    for x in rays:
        a0, b0, c0, C0, w0, v0, u0, W0, V0, U0 = x
        h = w0 - (b0 - a0)
        if c0 != C0 or (v0, u0, W0, V0, U0) != (
            h + a0 - c0,
            h + c0 - b0,
            h + a0 - b0,
            h + c0 - a0,
            h + b0 - c0,
        ):
            return False
        assert h >= c0 - a0 and h + c0 - a0 <= a0 and 3 * h <= a0 + b0
    return True


def descend(s, t, mode):
    sg = (s, t)
    table: Dict[Any, Dict[str, Any]] = {}
    cnt: Counter[str] = Counter()

    def run(B):
        if not B:
            return None
        R = tuple(sorted(r for r, _ in B))
        if R in table:
            assert table[R]["done"]
            return table[R]["id"]
        node = table[R] = dict(rays=R, id=len(table), done=False)
        r0 = lin(*R)
        assert r0[0] > 0 and 0 < r0[0] <= r0[1] <= r0[2] <= r0[3]
        if any(r[4] != r[7] for r in R):
            assert all(r[2] <= 2 * r[1] for r in R)
        iso = equal_map(R, sg, r0)
        if iso:
            cnt["iso"] += 1
            node["map"] = iso
        elif cycle(sg, R):
            cnt["cycle"] += 1
            node["cycle"] = True
        else:
            P, M, T, ends, _n = remaining(R, sg, r0)
            W0 = front(P + M)
            assert W0, (s, t, mode, "no signed vector", r0)
            for how, z in [("cut", mul(3, c)), ("tail", lin(c, mul(3, b)))]:
                v0 = heights(z, R)
                assert any(le(x, v0) for x in W0), (sg, mode, how, r0)
            for v0, _z in ends:
                assert any(le(x, v0) for x in W0), (sg, mode, "line", r0)
            cnt["branches"] += 1
            cnt["pairs"] += len(P) * len(M)
            node.update(P=[T[i] for i in P], M=[T[j] for j in M], links={})
            for e, i in enumerate(P):
                for f0, j in enumerate(M):
                    assert i != j
                    A = clip(B, diff(T[i], T[j]), True)
                    if not A:
                        continue
                    for h in W0:
                        if h != i and h != j:
                            A = clip(A, diff(T[h], T[i]))
                        if not A:
                            break
                    if A:
                        cnt["edges"] += 1
                        node["links"][f"{e},{f0}"] = run(A)
        node["done"] = True
        return node["id"]

    assert run(start(s, t, mode)) == 0
    cnt["nodes"] = len(table)
    assert cnt["nodes"] == cnt["iso"] + cnt["cycle"] + cnt["branches"]
    return dict(signs=sg, mode=mode, stats=dict(cnt), extra={}, nodes=list(table.values()))


def generate_trees() -> Tuple[List[Dict[str, Any]], Dict[str, int], str]:
    """Generate all 11 trees, returning (parsed_json_trees, total_stats, raw_sha256)."""
    proofs = []
    stats: Counter[str] = Counter()
    for m in (0, 1, 2):
        for s, t in product((1, -1), repeat=2):
            if m == 0 and s < t:
                continue
            tree = descend(s, t, m)
            proofs.append(tree)
            stats.update(tree["stats"])
    raw = json.dumps(proofs, sort_keys=True, separators=(',', ':')).encode("utf-8")
    digest = sha256(raw).hexdigest()
    return json.loads(raw), dict(stats), digest
