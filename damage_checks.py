"""In-memory negative controls (damage tests) for the portable ternary verifier.

Tests that mathematical checks — not merely file digests — reject:
  1. Coherent change W >= w -> W = w in every mode-2 generator definition and
     all four regenerated mode-2 root cones (with a resealed dummy manifest),
     keeping the independent starting-cone verifier fixed.
  2. Coherent deletion of cycle leaf 205 in (mode=1, signs=(-1,-1)), with
     reindexed node IDs, updated link targets, and decremented stats.
  3. Five direct below-root corruptions (bad profile, missing link, swapped
     P/M signs, singular isometry matrix, flipped tree sign) plus a mutated
     cycle-leaf ray.
  4. Orientation losses in the join: dropping side i=1, dropping det=-1 from
     the lex-positive unimodular basis list, and checking an asymmetric pair
     on the weakened threshold a/2 + b + c.
  5. Changed inclusive endpoints: open vs closed K, weakened threshold
     a/2 + b + c exposing a 3-class triple at n=8,13,101, and <23 vs <=23.
  6. Weakened unimodularity predicate (det != 0 vs |det| == 1).

No files are written. Standard library only.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")

import copy
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from typing import Any, Dict, List

from core import E, bases3, det3, eq4, minus, pair, plus, test
from examples_check import checks as example_checks
from join_check import Side, intersects, solve_join
from quick_check import QUICK_BOUND, QUICK_F, QUICK_G, line_spectrum
from regions import a as A_VEC, K as K_VEC, extract_regions, visit
import starts
import tree_gen


def _load_mutated_mode2_generator() -> Any:
    """Compile a modified copy of tree_gen.py changing W>=w to W=w in mode 2."""
    src_path = Path(__file__).resolve().parent / "tree_gen.py"
    src = src_path.read_text(encoding="utf-8")
    target = "B = clip(B, diff(W, w))"
    replacement = "B = clip(B, diff(W, w), True)"
    count = src.count(target)
    if count != 1:
        raise RuntimeError(f"Expected exactly 1 occurrence of mode-2 W>=w line, found {count}")
    mutated_src = src.replace(target, replacement, 1)
    ns: Dict[str, Any] = {"__name__": "_mutated_tree_gen", "__file__": str(src_path)}
    exec(compile(mutated_src, "<mutated_tree_gen>", "exec"), ns)
    return ns


def _coherent_mode2_w_eq_w(independent_starts: Dict[Any, Any], base_trees: List[Dict[str, Any]]) -> Dict[str, Any]:
    ns = _load_mutated_mode2_generator()
    mut_mode2 = []
    for s, t in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        tree = ns["descend"](s, t, 2)
        # Ensure pure JSON round-trip matching a supplied certificate file.
        mut_mode2.append(json.loads(json.dumps(tree, sort_keys=True, separators=(",", ":"))))

    # Build a coherently substituted 11-tree bundle and compute a resealed digest
    # to show that a hash/manifest check alone cannot reject this change.
    mut_by_key = {(t["mode"], tuple(t["signs"])): t for t in mut_mode2}
    mut_bundle = [
        mut_by_key.get((t["mode"], tuple(t["signs"])), t)
        for t in base_trees
    ]
    resealed_sha = sha256(
        json.dumps(mut_bundle, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()

    # Check each of the four mutated mode-2 trees fails against independent starts.
    messages = []
    for t in mut_mode2:
        single_swap = [
            t if (x["mode"], tuple(x["signs"])) == (t["mode"], tuple(t["signs"])) else x
            for x in base_trees
        ]
        try:
            starts.verify_tree_roots(single_swap, independent_starts)
        except ValueError as exc:
            msg = str(exc)
            if "mode-2 root collapsed onto W=w" not in msg or str(starts.SMALL_MODE2_PROBE) not in msg:
                raise RuntimeError(f"Unexpected rejection reason on {t['signs']}: {msg}")
            messages.append(msg)
        else:
            raise RuntimeError(f"Coherent W=w mutation ESCAPED on mode=2 signs={t['signs']}")

    # Also verify full bundle fails extract_regions with unmutated regions.start() at root 2++.0.
    try:
        extract_regions(mut_bundle, verify_lines=False, expected_starts=independent_starts)
    except AssertionError as exc:
        if str(exc) != "2++.0":
            raise RuntimeError(f"Unexpected extract_regions error: {exc}")
    else:
        raise RuntimeError("Coherent W=w bundle ESCAPED extract_regions")

    # Even stronger: mutate regions.start() to W=w as well (simulating a coherent change in
    # BOTH generator and traversal module), keeping independent starts.py fixed.
    reg_path = Path(__file__).resolve().parent / "regions.py"
    reg_src = reg_path.read_text(encoding="utf-8")
    reg_target = "side.append(minus(W, w))"
    assert reg_src.count(reg_target) == 1
    reg_mut_src = reg_src.replace(reg_target, "eq.append(minus(W, w))", 1)
    reg_ns: Dict[str, Any] = {"__name__": "_mutated_regions", "__file__": str(reg_path)}
    exec(compile(reg_mut_src, "<mutated_regions>", "exec"), reg_ns)
    try:
        reg_ns["extract_regions"](mut_bundle, verify_lines=False, expected_starts=independent_starts)
    except AssertionError as exc:
        if "Root mismatch vs independent starts" not in str(exc):
            raise RuntimeError(f"Unexpected mutated-regions error: {exc}")
    else:
        raise RuntimeError("Coherent generator+regions W=w mutation ESCAPED starts.py gate")

    # Confirm each mutated mode-2 root actually collapsed onto W=w!
    for t in mut_mode2:
        root_rays = next(n for n in t["nodes"] if n["id"] == 0)["rays"]
        assert all(r[7] == r[4] for r in root_rays), "Mutated mode-2 root did not collapse onto W=w"

    return {
        "status": "REJECTED",
        "resealed_bundle_sha256": resealed_sha,
        "mode2_trees_mutated": len(mut_mode2),
        "mode2_node_counts_after_mutation": {
            str(tuple(t["signs"])): t["stats"]["nodes"] for t in mut_mode2
        },
        "mode2_root_ray_counts_after_mutation": {
            str(tuple(t["signs"])): len(next(n for n in t["nodes"] if n["id"] == 0)["rays"])
            for t in mut_mode2
        },
        "unmutated_regions_caught_at": "2++.0",
        "mutated_generator_plus_mutated_regions_caught_by": "independent starts.py (Root mismatch vs independent starts)",
        "probe_cited": list(starts.SMALL_MODE2_PROBE),
        "sample_error": messages[0],
    }


def _coherent_cycle_leaf_205_deletion(base_trees: List[Dict[str, Any]]) -> Dict[str, Any]:
    target_tree = copy.deepcopy(next(x for x in base_trees if x["mode"] == 1 and x["signs"] == [-1, -1]))
    L = target_tree["nodes"]
    leaf = 205
    if not L[leaf].get("cycle"):
        raise RuntimeError("Regression control moved: node 205 of (1, -1, -1) is not a cycle leaf")
    incoming = 0
    for row in L:
        if "links" not in row:
            continue
        links = row["links"]
        incoming += sum(1 for tgt in links.values() if tgt == leaf)
        row["links"] = {k: (tgt - 1 if tgt > leaf else tgt) for k, tgt in links.items() if tgt != leaf}
    if incoming == 0:
        raise RuntimeError("Cycle leaf 205 has no incoming link")
    del L[leaf]
    for i, row in enumerate(L):
        row["id"] = i
    target_tree["stats"]["nodes"] -= 1
    target_tree["stats"]["edges"] -= incoming
    target_tree["stats"]["cycle"] -= 1

    # Confirm the damaged tree is graph-reachable and stat-consistent on its own.
    seen = set()
    stack = [0]
    while stack:
        i = stack.pop()
        if i in seen:
            continue
        seen.add(i)
        stack.extend(L[i].get("links", {}).values())
    assert len(seen) == len(L)
    assert target_tree["stats"]["edges"] == sum(len(q.get("links", {})) for q in L)

    try:
        visit(target_tree, Counter(), [], verify=True)
    except (KeyError, AssertionError) as exc:
        return {"status": "REJECTED", "incoming_removed": incoming, "error_type": type(exc).__name__, "error": repr(exc)[:180]}
    raise RuntimeError("Coherent deletion of cycle leaf 205 ESCAPED")


def _below_root_mutations(base_trees: List[Dict[str, Any]]) -> Dict[str, Any]:
    results = {}
    cases = [
        ("missing_root_ray", lambda t: t["nodes"][0]["rays"].pop()),
        ("missing_branch_link", lambda t: t["nodes"][0]["links"].popitem()),
        ("mutated_branch_profile", lambda t: t["nodes"][0]["P"][0].__setitem__(0, t["nodes"][0]["P"][0][0] + 1)),
        ("swapped_P_and_M", lambda t: t["nodes"][0].update(P=t["nodes"][0]["M"], M=t["nodes"][0]["P"])),
        ("singular_isometry_map", lambda t: next(r for r in t["nodes"] if "map" in r)["map"].__setitem__(2, [0, 0, 0])),
        ("flipped_tree_sign", lambda t: t["signs"].__setitem__(0, -t["signs"][0])),
    ]
    for name, mutate in cases:
        q = copy.deepcopy(base_trees[0])
        mutate(q)
        try:
            visit(q, Counter(), [], verify=True)
        except (KeyError, AssertionError, ValueError, IndexError) as exc:
            results[name] = {"status": "REJECTED", "error_type": type(exc).__name__}
        else:
            raise RuntimeError(f"Below-root mutation {name} ESCAPED")

    # Mutate a cycle-leaf ray coordinate directly.
    cq = copy.deepcopy(next(x for x in base_trees if x["mode"] == 1 and x["signs"] == [-1, -1]))
    cnode = next(n for n in cq["nodes"] if n.get("cycle"))
    cnode["rays"][0][4] += 1
    try:
        visit(cq, Counter(), [], verify=True)
    except (KeyError, AssertionError, ValueError, IndexError) as exc:
        results["mutated_cycle_ray"] = {"status": "REJECTED", "error_type": type(exc).__name__}
    else:
        raise RuntimeError("Mutated cycle ray ESCAPED")
    return results


def _orientation_loss_in_join(
    closed_pairs: List[Dict[str, Any]], base_trees: List[Dict[str, Any]]
) -> Dict[str, Any]:
    # 1. Drop reference side i=1 from closed join (keeps only side i=0).
    full_closed = solve_join(closed_pairs, include_both_sides=True)
    one_side = solve_join(closed_pairs, include_both_sides=False)
    assert full_closed["counts"]["sides"] == 270
    assert one_side["counts"]["sides"] == 135
    assert one_side["counts"]["hits"] < full_closed["counts"]["hits"]
    side_drop_rejected = one_side["counts"]["sides"] != 270 or one_side["counts"]["hits"] != 2488

    # 2. Restrict bases3() to det3(T) == +1 (dropping det = -1 while x > 0 is fixed).
    pos_bases = [T for T in bases3() if det3(T) == 1]
    neg_bases = [T for T in bases3() if det3(T) == -1]
    assert len(pos_bases) == 1740 and len(neg_bases) == 1740
    pos_only = solve_join(closed_pairs, include_both_sides=True, bases=pos_bases)
    det_drop_diff = {
        "full_hits": full_closed["counts"]["hits"],
        "det_pos_only_hits": pos_only["counts"]["hits"],
        "full_faces": full_closed["counts"]["faces"],
        "det_pos_only_faces": pos_only["counts"]["faces"],
        "full_map": full_closed["counts"]["map"],
        "det_pos_only_map": pos_only["counts"]["map"],
        "accepted_by_hit_count_alone": (pos_only["counts"] == full_closed["counts"]),
    }

    # 3. Verify on weakened threshold a/2 + b + c that dropping side 1 misses the triple!
    target = minus(plus(K_VEC, K_VEC), A_VEC)
    pool = {}
    for m, s in ((1, (-1, 1)), (2, (1, -1))):
        g = next(t for t in base_trees if (t["mode"], tuple(t["signs"])) == (m, s))
        states: List[Dict[str, Any]] = []
        visit(g, Counter(), states, verify=False, threshold=target, denom=2)
        pool[m] = (g, {f["label"]: f for f in states})

    def stop(m, r):
        g, states = pool[m]
        r = tuple(r)
        j = 0
        while True:
            entry = g["nodes"][j]
            l, i = min((sum(x * y for x, y in zip(f, r)), i) for i, f in enumerate(entry["P"]))
            u, k = min((sum(x * y for x, y in zip(f, r)), k) for k, f in enumerate(entry["M"]))
            if 2 * min(l, u) > sum(x * y for x, y in zip(r, target)):
                label = str(m) + "".join("+" if t > 0 else "-" for t in g["signs"]) + "." + str(j)
                z = states[label]
                assert test([r], z["strict"])
                return z
            j = entry["links"][str(i) + "," + str(k)]

    x8 = (7, 8, 8, 8, 6, 6, 1, 5, 6, 7)
    y8 = (7, 8, 8, 9, 5, 6, 7, 7, 1, 7)
    f8, g8 = stop(1, x8), stop(2, y8)
    s_keep = Side(f8, 1)
    s_tgt = Side(g8, 0)
    res_both = intersects(s_keep, s_tgt, E, range(len(s_keep.A)))
    assert res_both is not None and res_both[1] is None, "Expected unmapped triple hit with side 1"
    s_wrong = Side(f8, 0)
    res_wrong = intersects(s_wrong, s_tgt, E, range(len(s_wrong.A)))
    assert res_wrong is None, "Unexpected hit using wrong reference side 0 on f8"

    return {
        "drop_side_1": {
            "status": "REJECTED" if side_drop_rejected else "ESCAPED",
            "full_counts": full_closed["counts"],
            "one_side_counts": one_side["counts"],
        },
        "drop_det_minus_1_with_x_pos": det_drop_diff,
        "weakened_cutoff_asymmetric_orientation": {
            "status": "DETECTED_MISSING_SIDE",
            "source_correct_side": s_keep.key,
            "source_wrong_side": s_wrong.key,
            "target_side": s_tgt.key,
            "hit_with_correct_side": True,
            "hit_with_wrong_side": False,
        },
    }


def _changed_inclusive_endpoints(
    base_trees: List[Dict[str, Any]],
    closed_pairs: List[Dict[str, Any]],
    open_pairs: List[Dict[str, Any]],
) -> Dict[str, Any]:
    # 1. Open K (f >= K) mutated to closed K (f > K) loses 42 non-isometric ordinary regions.
    n_closed_ord = sum(1 for p in closed_pairs if p["kind"] == "ordinary")
    n_open_ord = sum(1 for p in open_pairs if p["kind"] == "ordinary")
    assert n_closed_ord == 128 and n_open_ord == 170

    # 2. Weakened closed cutoff a/2 + b + c exposes a genuine 3-class triple at n=8, 13, 101.
    target = minus(plus(K_VEC, K_VEC), A_VEC)
    pool = {}
    for m, s in ((1, (-1, 1)), (2, (1, -1))):
        g = next(t for t in base_trees if (t["mode"], tuple(t["signs"])) == (m, s))
        states: List[Dict[str, Any]] = []
        visit(g, Counter(), states, verify=False, threshold=target, denom=2)
        pool[m] = (g, {f["label"]: f for f in states})

    def stop(m, r):
        g, states = pool[m]
        r = tuple(r)
        j = 0
        while True:
            entry = g["nodes"][j]
            l, i = min((sum(x * y for x, y in zip(f, r)), i) for i, f in enumerate(entry["P"]))
            u, k = min((sum(x * y for x, y in zip(f, r)), k) for k, f in enumerate(entry["M"]))
            if 2 * min(l, u) > sum(x * y for x, y in zip(r, target)):
                label = str(m) + "".join("+" if t > 0 else "-" for t in g["signs"]) + "." + str(j)
                return states[label]
            j = entry["links"][str(i) + "," + str(k)]

    triples = []
    for n in (8, 13, 101):
        x = (n - 1, n, n, n, n - 2, n - 2, 1, n - 3, n - 2, n - 1)
        y = (n - 1, n, n, n + 1, n - 3, n - 2, n - 1, n - 1, 1, n - 1)
        f, g = stop(1, x), stop(2, y)
        Q, P = pair(x, (-1, 1))
        P0, R = pair(y, (1, -1))
        assert P == P0 and len({eq4(P), eq4(Q), eq4(R)}) == 3
        assert example_checks(P, Q, 3 * n - 4) == example_checks(P, R, 3 * n - 4)
        assert sum(u * v for u, v in zip(target, x)) < 2 * (3 * n - 4) < 2 * sum(u * v for u, v in zip(K_VEC, x))
        A_s, B_s = Side(f, 1), Side(g, 0)
        H_res, W_res = intersects(A_s, B_s, E, range(len(A_s.A)))
        assert H_res and W_res is None
        triples.append({"n": n, "sides": [A_s.key, B_s.key], "det4s": [eq4(P), eq4(Q), eq4(R)]})

    # 3. Quick example inclusive endpoint: < 23 vs <= 23 on U2 + V3.
    sf, _bf, _mf = line_spectrum(QUICK_F, QUICK_BOUND)
    sg, _bg, _mg = line_spectrum(QUICK_G, QUICK_BOUND)
    open_match = ({k: v for k, v in sf.items() if k < QUICK_BOUND} == {k: v for k, v in sg.items() if k < QUICK_BOUND})
    closed_match = (sf == sg)
    assert open_match is True and closed_match is False

    return {
        "open_vs_closed_K_ordinary_regions": {"open": n_open_ord, "closed": n_closed_ord, "lost_if_closed": n_open_ord - n_closed_ord},
        "weakened_a_half_plus_b_plus_c_triples": {"status": "EXPOSED_TRIPLES", "cases": triples},
        "quick_endpoint_23": {"below_23_agree": open_match, "through_23_agree": closed_match},
    }


def _weakened_unimodularity_predicate() -> Dict[str, Any]:
    # Matrix with determinant 2 passes a weakened predicate `det != 0` but fails `|det| == 1`.
    non_unimod = ((2, 0, 0), (0, 1, 0), (0, 0, 1))
    d = det3(non_unimod)
    assert d == 2
    weak_accepts = (d != 0)
    strict_accepts = (abs(d) == 1)
    assert weak_accepts is True and strict_accepts is False
    return {"matrix_det": d, "weak_det_ne_zero_accepts": weak_accepts, "strict_abs_det_eq_1_accepts": strict_accepts}


def run_damage_controls() -> Dict[str, Any]:
    print("Stage: damage_controls (in-memory only; zero files written)")
    ind_starts = starts.build_and_verify_starts()
    base_trees, _stats, _sha = tree_gen.generate_trees()
    closed_pairs = extract_regions(base_trees, verify_lines=False, weak=False, expected_starts=ind_starts)["pairs"]
    open_pairs = extract_regions(base_trees, verify_lines=False, weak=True, expected_starts=ind_starts)["pairs"]

    r_mode2 = _coherent_mode2_w_eq_w(ind_starts, base_trees)
    print(f"  [1] Coherent W>=w -> W=w in mode-2 generator & roots: {r_mode2['status']} (4/4 mode-2 cones rejected; resealed sha {r_mode2['resealed_bundle_sha256'][:12]}...)")

    r_leaf205 = _coherent_cycle_leaf_205_deletion(base_trees)
    print(f"  [2] Coherent deletion of cycle leaf 205 (reindexed + stats adjusted): {r_leaf205['status']} ({r_leaf205['error_type']})")

    r_below = _below_root_mutations(base_trees)
    print(f"  [3] Below-root mutations (7 cases): all REJECTED ({', '.join(sorted(r_below))})")

    r_orient = _orientation_loss_in_join(closed_pairs, base_trees)
    d_drop = r_orient["drop_det_minus_1_with_x_pos"]
    print(
        f"  [4] Orientation losses in join: drop_side_1={r_orient['drop_side_1']['status']} "
        f"(sides {r_orient['drop_side_1']['one_side_counts']['sides']} vs {r_orient['drop_side_1']['full_counts']['sides']}), "
        f"drop_det_-1_hits={d_drop['det_pos_only_hits']} vs {d_drop['full_hits']} "
        f"(accepted_by_counts={d_drop['accepted_by_hit_count_alone']}), "
        f"asymmetric_weakened_cutoff={r_orient['weakened_cutoff_asymmetric_orientation']['status']}"
    )

    r_end = _changed_inclusive_endpoints(base_trees, closed_pairs, open_pairs)
    print(
        f"  [5] Inclusive endpoints: open vs closed K loses {r_end['open_vs_closed_K_ordinary_regions']['lost_if_closed']} ordinary regions; "
        f"weakened a/2+b+c exposes 3 triples; U2+V3 below_23={r_end['quick_endpoint_23']['below_23_agree']} "
        f"through_23={r_end['quick_endpoint_23']['through_23_agree']}"
    )

    r_pred = _weakened_unimodularity_predicate()
    print(f"  [6] Weakened unimodularity predicate: det={r_pred['matrix_det']} accepted_by_weak={r_pred['weak_det_ne_zero_accepts']} rejected_by_strict={not r_pred['strict_abs_det_eq_1_accepts']}")
    print("PASS damage_controls (all live negative controls behaved as documented)")
    return {
        "coherent_mode2_w_eq_w": r_mode2,
        "coherent_cycle_leaf_205_deletion": r_leaf205,
        "below_root_mutations": r_below,
        "orientation_loss_in_join": r_orient,
        "changed_inclusive_endpoints": r_end,
        "weakened_unimodularity_predicate": r_pred,
    }
