"""Quick exact example: U2 + V3, line vs signed counts, covolume, and 23 endpoint.

Origin: written directly for the portable reader using exact integer inverse-
diagonal ellipsoid bounds. Demonstrates one small equal-covolume pair only.

Standard library only. Writes no files.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from typing import Dict, List, Tuple

Form = Tuple[int, int, int, int, int, int]  # (a, b, c, w, v, u) additive

# U2 + V3 in additive coordinates: a x^2 + b y^2 + c z^2 + w xy + v xz + u yz
QUICK_F: Form = (6, 7, 9, 2, 1, 4)
QUICK_G: Form = (6, 7, 9, 1, 4, -1)
QUICK_BOUND: int = 23


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def four_det(f: Form) -> int:
    """Return 4 * det(G) where G has off-diagonal entries w/2, v/2, u/2."""
    a, b, c, w, v, u = f
    return 4 * a * b * c + w * v * u - a * u * u - b * v * v - c * w * w


def eval_form(f: Form, x: int, y: int, z: int) -> int:
    a, b, c, w, v, u = f
    return a * x * x + b * y * y + c * z * z + w * x * y + v * x * z + u * y * z


def is_reduced_and_pd(f: Form) -> bool:
    a, b, c, w, v, u = f
    return (
        0 < a <= b <= c
        and abs(w) <= a
        and abs(v) <= a
        and abs(u) <= b
        and (w * v * u >= 0 or abs(w) + abs(v) + abs(u) <= a + b)
        and 4 * a * b - w * w > 0
        and four_det(f) > 0
    )


def line_spectrum(f: Form, bound: int) -> Tuple[Dict[int, int], List[int], Tuple[int, int, int]]:
    """Exact antipodal line counts (one per {+v, -v}) for nonzero vectors of norm <= bound."""
    require(is_reduced_and_pd(f), f"Form not reduced PD: {f}")
    a, b, c, w, v, u = f
    d4 = four_det(f)
    # Inverse-diagonal Cauchy-Schwarz box: x_i^2 <= bound * (G^-1)_{ii}.
    box = [
        isqrt((bound * (4 * b * c - u * u)) // d4),
        isqrt((bound * (4 * a * c - v * v)) // d4),
        isqrt((bound * (4 * a * b - w * w)) // d4),
    ]
    counts: Counter[int] = Counter()
    minima: List[int | None] = [None, None, None]
    for x, y, z in product(*(range(-r, r + 1) for r in box)):
        if (x, y, z) <= (0, 0, 0):
            continue
        val = eval_form(f, x, y, z)
        if val <= bound:
            counts[val] += 1
            for idx, coord in enumerate((x, y, z)):
                if coord != 0 and (minima[idx] is None or val < minima[idx]):
                    minima[idx] = val
    require(minima == [a, b, c], f"Successive minima mismatch: {minima} vs {[a, b, c]}")
    return dict(sorted(counts.items())), box, (minima[0], minima[1], minima[2])


def run_quick_check(inclusive_bound: int = QUICK_BOUND, verbose: bool = True) -> Dict[str, object]:
    """Check the U2 + V3 pair and contrast below 23 (open) vs through 23 (closed)."""
    f, g = QUICK_F, QUICK_G
    df = four_det(f)
    dg = four_det(g)
    require(df == dg and df > 0, f"Volume mismatch: {df} vs {dg}")
    vol_sq = Fraction(df, 4)

    a, b, c = f[:3]
    K = a + b + c
    J = c + 2 * b
    require(f[:3] == g[:3] == (6, 7, 9), "Unexpected diagonal")
    require(K == 22 and J == 23 and inclusive_bound == 23, "Unexpected threshold constants")

    sf, box_f, min_f = line_spectrum(f, inclusive_bound)
    sg, box_g, min_g = line_spectrum(g, inclusive_bound)

    all_vals = sorted(set(sf) | set(sg))
    below_f = {k: v for k, v in sf.items() if k < inclusive_bound}
    below_g = {k: v for k, v in sg.items() if k < inclusive_bound}
    require(below_f == below_g, "Unexpected difference strictly below 23")
    require(sf.get(inclusive_bound, 0) == 1 and sg.get(inclusive_bound, 0) == 0, "Unexpected count at 23")

    # Verify the two signed counts are literally 2 * line_count (multiplied once).
    signed_f_23 = 2 * sf.get(inclusive_bound, 0)
    signed_g_23 = 2 * sg.get(inclusive_bound, 0)
    require((signed_f_23, signed_g_23) == (2, 0), "Unexpected signed counts at 23")

    # Also verify no {-1,0,1} unimodular map sends f to g (not isometric at all; proved at 23).
    # Separation at 23 already proves non-isometry!
    if verbose:
        print("Stage: quick_example (U2 + V3 at threshold 23)")
        print("  Coordinate convention: (a, b, c | w, v, u) = a x^2 + b y^2 + c z^2 + w xy + v xz + u yz")
        print("  Gram off-diagonal entries are halved (G_12 = w/2, G_13 = v/2, G_23 = u/2).")
        print(f"  f = {f}   successive squared minima = {min_f}   box = {box_f}")
        print(f"  g = {g}   successive squared minima = {min_g}   box = {box_g}")
        print(f"  Covolume check: 4*det(G_f) = {df}, 4*det(G_g) = {dg}, det(G) = {vol_sq} (covolume = sqrt({vol_sq}))")
        print(f"  Cutoffs: K = a+b+c = {K}, J = c+2b = {J}, 3c = {3 * c}")
        print("  Complete spectrum through 23 (signed counts = 2 * lines, doubled once):")
        print("    squared_length | f_signed (lines) | g_signed (lines) | status")
        for val in all_vals:
            fl, gl = sf.get(val, 0), sg.get(val, 0)
            st = "EQUAL" if fl == gl else "DIFFER"
            print(f"    {val:14d} | {2 * fl:8d} ({fl:5d}) | {2 * gl:8d} ({gl:5d}) | {st}")
        print(f"  Below 23 (open < 23):      AGREE on all {len(below_f)} lengths ({2 * sum(below_f.values())} signed vectors, {sum(below_f.values())} lines)")
        print(f"  Through 23 (closed <= 23): DIFFER at 23 (f: {signed_f_23} signed / {sf.get(23, 0)} line, g: {signed_g_23} signed / {sg.get(23, 0)} lines)")
        print("  Note: below J = 23 leaves this pair matching; through J = 23 separates it.")
        print("        Because it is only two classes, it does not contradict the at-most-two result at K = 22 <= J.")
        print("  LIMITATIONS (--quick):")
        print("    Checks only one explicit equal-covolume pair through 23.")
        print("    Does NOT reconstruct the 11 starting cones, traverse the search tree,")
        print("    verify the 7 J-exceptions or 11 cycle leaves, run the K joins,")
        print("    check volume faces or coefficient regions, or verify the infinite families.")
        print("    Run `python -I -B check.py` (no --quick) for the full exact verification.")
    return {
        "det4": df,
        "det": str(vol_sq),
        "K": K,
        "J": J,
        "below_23_agree": below_f == below_g,
        "through_23_agree": sf == sg,
        "line_counts_23": [sf.get(23, 0), sg.get(23, 0)],
        "signed_counts_23": [signed_f_23, signed_g_23],
        "distinct_lengths_below_23": len(below_f),
        "lines_below_23": sum(below_f.values()),
    }
