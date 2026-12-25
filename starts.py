"""Independent starting-cone reconstruction from the written definitions.

Origin: written independently from the mathematical definitions of the ternary
reduction (successive minima basis, additive mixed coefficients, negative-sign
bounds, and the three starting modes). Shares no code with the tree generator
or the cone-traversal modules.

Coordinate order: (a, b, c, C, w, v, u, W, V, U)
  (The three-minimum manuscript writes d for C.)

Forms (additive coordinates; Gram off-diagonal entries are halved):
  f(x, y, z) = a*x^2 + b*y^2 + c*z^2 + w*x*y + v*x*z + eps*u*y*z
  g(x, y, z) = a*x^2 + b*y^2 + C*z^2 + W*x*y + V*x*z + eta*U*y*z
  with eps, eta in {+1, -1}.

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

import math
from collections import deque
from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple

VARS = ("a", "b", "c", "C", "w", "v", "u", "W", "V", "U")
IDX = {name: i for i, name in enumerate(VARS)}
DIM_AMBIENT = 10

Vec = Tuple[int, ...]
Constraint = Tuple[str, Vec, bool]  # (label, coeffs, is_equality)

# Canonical 11 starting cone specifications.
# Mode 0 orders signs up to exchanging f and g: choose (+1,+1), (+1,-1), (-1,-1).
CONE_SPECS: Tuple[Tuple[int, int, int], ...] = (
    (0, 1, 1),
    (0, 1, -1),
    (0, -1, -1),
    (1, 1, 1),
    (1, 1, -1),
    (1, -1, 1),
    (1, -1, -1),
    (2, 1, 1),
    (2, 1, -1),
    (2, -1, 1),
    (2, -1, -1),
)

# Small hand-checkable witness valid in the strict interior of all four mode-2 cones.
# Satisfies a=4>0, a<b=5<c=7<C=9, c=a+b-W=7, W=2>w=1, w+v+u=3<9, W+V+U=4<9.
SMALL_MODE2_PROBE: Vec = (4, 5, 7, 9, 1, 1, 1, 2, 1, 1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _make_vec(entries: Dict[str, int]) -> Vec:
    v = [0] * DIM_AMBIENT
    for k, val in entries.items():
        v[IDX[k]] = val
    return tuple(v)


def _dot(u: Vec, v: Vec) -> int:
    return sum(x * y for x, y in zip(u, v, strict=True))


def _primitive(v: Sequence[int]) -> Vec:
    g = 0
    for x in v:
        g = math.gcd(g, abs(x))
    require(g > 0, "Zero vector cannot be made primitive")
    return tuple(x // g for x in v)


def build_constraints(mode: int, eps: int, eta: int) -> List[Constraint]:
    """Build literal defining inequalities and equalities for one starting cone."""
    require(mode in (0, 1, 2), f"Invalid mode: {mode}")
    require(eps in (1, -1) and eta in (1, -1), f"Invalid signs: {(eps, eta)}")

    cons: List[Constraint] = []
    for name in VARS:
        cons.append((f"{name}>=0", _make_vec({name: 1}), False))

    cons.append(("b-a>=0", _make_vec({"b": 1, "a": -1}), False))
    cons.append(("c-b>=0", _make_vec({"c": 1, "b": -1}), False))
    cons.append(("C-c>=0", _make_vec({"C": 1, "c": -1}), False))

    cons.append(("a-w>=0", _make_vec({"a": 1, "w": -1}), False))
    cons.append(("a-v>=0", _make_vec({"a": 1, "v": -1}), False))
    cons.append(("b-u>=0", _make_vec({"b": 1, "u": -1}), False))
    cons.append(("a-W>=0", _make_vec({"a": 1, "W": -1}), False))
    cons.append(("a-V>=0", _make_vec({"a": 1, "V": -1}), False))
    cons.append(("b-U>=0", _make_vec({"b": 1, "U": -1}), False))

    if eps == -1:
        cons.append(
            ("a+b-w-v-u>=0", _make_vec({"a": 1, "b": 1, "w": -1, "v": -1, "u": -1}), False)
        )
    if eta == -1:
        cons.append(
            ("a+b-W-V-U>=0", _make_vec({"a": 1, "b": 1, "W": -1, "V": -1, "U": -1}), False)
        )

    if mode == 0:
        cons.append(("C-c=0", _make_vec({"C": 1, "c": -1}), True))
        cons.append(("w-W=0", _make_vec({"w": 1, "W": -1}), True))
    elif mode == 1:
        cons.append(("C-c=0", _make_vec({"C": 1, "c": -1}), True))
        cons.append(("w-W>=0", _make_vec({"w": 1, "W": -1}), False))
        cons.append(("a+b-c>=0", _make_vec({"a": 1, "b": 1, "c": -1}), False))
    else:
        cons.append(("a+b-W-c=0", _make_vec({"a": 1, "b": 1, "W": -1, "c": -1}), True))
        cons.append(("W-w>=0", _make_vec({"W": 1, "w": -1}), False))
    return cons


def _ddm_cut_halfspace(
    rays: List[Vec], masks: List[int], h: Vec, bit_idx: int
) -> Tuple[List[Vec], List[int]]:
    vals = [_dot(h, r) for r in rays]
    pos = [i for i, v in enumerate(vals) if v > 0]
    zero = [i for i, v in enumerate(vals) if v == 0]
    neg = [i for i, v in enumerate(vals) if v < 0]

    bit = 1 << bit_idx
    new_rays: List[Vec] = []
    new_masks: List[int] = []
    for i in pos:
        new_rays.append(rays[i])
        new_masks.append(masks[i])
    for i in zero:
        new_rays.append(rays[i])
        new_masks.append(masks[i] | bit)
    if not neg:
        return new_rays, new_masks

    n_old = len(rays)
    for i in pos:
        mi = masks[i]
        vi = vals[i]
        ri = rays[i]
        for j in neg:
            common = mi & masks[j]
            adj = True
            for k in range(n_old):
                if k != i and k != j and (masks[k] & common) == common:
                    adj = False
                    break
            if adj:
                nvj = -vals[j]
                comb = _primitive([nvj * ri[d] + vi * rays[j][d] for d in range(DIM_AMBIENT)])
                new_rays.append(comb)
                new_masks.append(common | bit)
    return new_rays, new_masks


def solve_cone(cons: Sequence[Constraint], reverse_non_orthant: bool = False) -> List[Vec]:
    rays: List[Vec] = [
        tuple(1 if j == i else 0 for j in range(DIM_AMBIENT)) for i in range(DIM_AMBIENT)
    ]
    masks: List[int] = [((1 << DIM_AMBIENT) - 1) ^ (1 << i) for i in range(DIM_AMBIENT)]

    rest = list(cons[DIM_AMBIENT:])
    if reverse_non_orthant:
        rest = list(reversed(rest))

    next_bit = DIM_AMBIENT
    for _label, h, is_eq in rest:
        rays, masks = _ddm_cut_halfspace(rays, masks, h, next_bit)
        next_bit += 1
        if is_eq:
            keep = [i for i, r in enumerate(rays) if _dot(h, r) == 0]
            rays = [rays[i] for i in keep]
            masks = [masks[i] for i in keep]

    uniq = sorted(set(rays))
    require(len(uniq) == len(rays), f"Duplicate rays from DDM: {len(rays)} -> {len(uniq)}")
    return uniq


def _rank_exact(rows: Sequence[Sequence[int]]) -> int:
    if not rows:
        return 0
    ncols = len(rows[0])
    mat = [[Fraction(x) for x in r] for r in rows]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        mat[r] = [x / pv for x in mat[r]]
        for i in range(r + 1, len(mat)):
            fac = mat[i][c]
            if fac != 0:
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
        r += 1
        if r == len(mat):
            break
    return r


def _is_pd_form(a: int, b: int, c: int, w: int, v: int, u: int, sgn: int) -> bool:
    m2 = 4 * a * b - w * w
    m3 = 4 * a * b * c + sgn * w * v * u - a * u * u - b * v * v - c * w * w
    return a > 0 and m2 > 0 and m3 > 0


def _is_psd_form(a: int, b: int, c: int, w: int, v: int, u: int, sgn: int) -> bool:
    m2s = (4 * a * b - w * w, 4 * a * c - v * v, 4 * b * c - u * u)
    m3 = 4 * a * b * c + sgn * w * v * u - a * u * u - b * v * v - c * w * w
    return a >= 0 and b >= 0 and c >= 0 and all(x >= 0 for x in m2s) and m3 >= 0


def verify_cone_complete(
    cons: Sequence[Constraint], rays: Sequence[Vec], eps: int, eta: int
) -> Dict[str, Any]:
    eq_rows = [h for _lbl, h, is_eq in cons if is_eq]
    in_cons = [(lbl, h) for lbl, h, is_eq in cons if not is_eq]

    for r in rays:
        require(any(x != 0 for x in r), "Zero ray found")
        require(_primitive(r) == r, f"Non-primitive ray found: {r}")
        for lbl, h, is_eq in cons:
            val = _dot(h, r)
            if is_eq:
                require(val == 0, f"Equality {lbl} failed on ray {r}: {val}")
            else:
                require(val >= 0, f"Inequality {lbl} failed on ray {r}: {val}")

    eq_rank = _rank_exact(eq_rows)
    expected_dim = DIM_AMBIENT - eq_rank
    ray_dim = _rank_exact(rays)
    require(ray_dim == expected_dim, f"Dimension mismatch: rays={ray_dim}, expected={expected_dim}")

    for r in rays:
        active = list(eq_rows) + [h for _lbl, h in in_cons if _dot(h, r) == 0]
        require(_rank_exact(active) == DIM_AMBIENT - 1, f"Non-extreme ray found: {r}")

    facet_masks: List[int] = []
    seen_masks = set()
    for _lbl, h in in_cons:
        mask = 0
        sub_rays = []
        for idx, r in enumerate(rays):
            if _dot(h, r) == 0:
                mask |= 1 << idx
                sub_rays.append(r)
        if not sub_rays or mask == (1 << len(rays)) - 1 or mask in seen_masks:
            continue
        if _rank_exact(sub_rays) == ray_dim - 1:
            seen_masks.add(mask)
            facet_masks.append(mask)

    n_facets = len(facet_masks)
    ridge_to_facets: Dict[int, set] = {}
    facet_adj: List[set] = [set() for _ in range(n_facets)]
    for i in range(n_facets):
        for j in range(i + 1, n_facets):
            inter = facet_masks[i] & facet_masks[j]
            if inter.bit_count() < ray_dim - 2:
                continue
            inter_rays = [rays[k] for k in range(len(rays)) if (inter >> k) & 1]
            if _rank_exact(inter_rays) == ray_dim - 2:
                ridge_to_facets.setdefault(inter, set()).update((i, j))
                facet_adj[i].add(j)
                facet_adj[j].add(i)

    require(len(ridge_to_facets) > 0, "No ridges found")
    require(
        all(len(fs) == 2 for fs in ridge_to_facets.values()),
        "Ridge incidence completeness failed (some ridge not in exactly 2 facets)",
    )
    seen = {0}
    q = deque([0])
    while q:
        cur = q.popleft()
        for nxt in facet_adj[cur]:
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    require(len(seen) == n_facets, "Facet-ridge graph is disconnected")

    for idx in range(len(rays)):
        cnt = sum(1 for fm in facet_masks if (fm >> idx) & 1)
        require(cnt >= ray_dim - 1, f"Ray {rays[idx]} lies on only {cnt} facets")

    a_pos = 0
    a_zero = 0
    for r in rays:
        a, b, c, C, w, v, u, W, V, U = r
        if a > 0:
            a_pos += 1
            require(
                _is_pd_form(a, b, c, w, v, u, eps) and _is_pd_form(a, b, C, W, V, U, eta),
                f"a>0 ray not strictly PD: {r}",
            )
        else:
            a_zero += 1
            require(
                _is_psd_form(a, b, c, w, v, u, eps) and _is_psd_form(a, b, C, W, V, U, eta),
                f"a=0 ray not PSD: {r}",
            )
    require(a_pos > 0, "Cone contains no ray with a > 0")

    return {
        "dim": ray_dim,
        "rays": len(rays),
        "a_pos": a_pos,
        "a_zero": a_zero,
        "facets": n_facets,
        "ridges": len(ridge_to_facets),
    }


def build_and_verify_starts() -> Dict[Tuple[int, int, int], List[Vec]]:
    """Build all 11 starting cones independently and certify each one."""
    out: Dict[Tuple[int, int, int], List[Vec]] = {}
    total_rays = 0
    for mode, eps, eta in CONE_SPECS:
        cons = build_constraints(mode, eps, eta)
        rays = solve_cone(cons, reverse_non_orthant=False)
        rays_rev = solve_cone(cons, reverse_non_orthant=True)
        require(rays == rays_rev, f"Constraint-order mismatch on {(mode, eps, eta)}")
        verify_cone_complete(cons, rays, eps, eta)

        if mode == 2:
            # Verify the explicit strict-interior probe with W > w and a > 0 is feasible.
            for lbl, h, is_eq in cons:
                val = _dot(h, SMALL_MODE2_PROBE)
                if is_eq:
                    require(val == 0, f"Mode-2 probe failed eq {lbl} on {(mode, eps, eta)}: {val}")
                else:
                    require(val > 0, f"Mode-2 probe not strict on {lbl} for {(mode, eps, eta)}: {val}")
            require(SMALL_MODE2_PROBE[IDX["W"]] > SMALL_MODE2_PROBE[IDX["w"]], "Probe W <= w")

        out[(mode, eps, eta)] = rays
        total_rays += len(rays)

    require(len(out) == 11, f"Expected 11 starting cones, got {len(out)}")
    require(total_rays == 643, f"Expected 643 total starting rays, got {total_rays}")
    return out


def verify_tree_roots(
    trees: Sequence[Dict[str, Any]], expected: Dict[Tuple[int, int, int], List[Vec]]
) -> None:
    """Reject any tree set whose root cones disagree with the independent starting cones."""
    require(len(trees) == 11, f"Expected 11 trees, got {len(trees)}")
    seen_keys = set()
    for t in trees:
        mode = t["mode"]
        signs = tuple(t["signs"])
        require(len(signs) == 2, f"Bad signs entry: {signs}")
        key = (mode, signs[0], signs[1])
        require(key in expected, f"Unexpected starting cone key: {key}")
        require(key not in seen_keys, f"Duplicate starting cone key: {key}")
        seen_keys.add(key)

        nodes = t["nodes"]
        root_nodes = [n for n in nodes if n["id"] == 0]
        require(len(root_nodes) == 1, f"Cone {key} missing unique root node id=0")
        supplied = sorted(tuple(int(x) for x in r) for r in root_nodes[0]["rays"])
        exp = expected[key]
        if supplied != exp:
            missing = set(exp) - set(supplied)
            extra = set(supplied) - set(exp)
            detail = ""
            if mode == 2 and all(r[IDX["W"]] == r[IDX["w"]] for r in supplied):
                detail = (
                    f" [mode-2 root collapsed onto W=w; excludes strict probe "
                    f"{SMALL_MODE2_PROBE} with W={SMALL_MODE2_PROBE[IDX['W']]} > "
                    f"w={SMALL_MODE2_PROBE[IDX['w']]} and a={SMALL_MODE2_PROBE[0]}>0]"
                )
            raise ValueError(
                f"Root ray mismatch for cone mode={mode} signs={signs}: "
                f"supplied={len(supplied)} expected={len(exp)} "
                f"missing={len(missing)} extra={len(extra)}{detail}"
            )
    require(seen_keys == set(expected), f"Missing starting cones: {set(expected) - seen_keys}")
