"""Portable standard-library verifier for ternary length-spectrum cutoffs.

Modes:
  python -I -B check.py --quick         Small explicit example (U2+V3 at 23).
  python -I -B check.py                 Full exact verification (no archives needed).
  python -I -B check.py --tree PATH     Verify an external .json/.json.gz tree file
                                        against the independent starting cones and
                                        run all downstream checks without regenerating.
  python -I -B check.py --damage        Run in-memory negative controls (mutations).
  python -I -B check.py --json-report   Emit a compact JSON summary at the end.

Standard library only. Python 3.10+ (tested on Python 3.11).
Writes no files during checks. Fails closed under python -O or missing modules.
"""

from __future__ import annotations

import sys

if not __debug__:
    raise SystemExit("FAIL: assertions are disabled (do not run with python -O).")
if sys.version_info < (3, 10):
    raise SystemExit(
        f"FAIL: Python 3.10+ required (static syntax requirement; tested on 3.11); got {sys.version.split()[0]}"
    )

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import time
from typing import Any, Dict, List

HERE = Path(__file__).resolve().parent
REQUIRED_MODULES = (
    "starts.py",
    "quick_check.py",
    "core.py",
    "tree_gen.py",
    "regions.py",
    "frontier_check.py",
    "join_check.py",
    "criteria_check.py",
    "examples_check.py",
    "damage_checks.py",
)


def _check_required_files() -> None:
    missing = [name for name in REQUIRED_MODULES if not (HERE / name).is_file()]
    if missing:
        raise SystemExit(f"FAIL: missing required reader module(s): {', '.join(missing)}")


_check_required_files()
sys.path.insert(0, str(HERE))

from core import bases3, det3  # noqa: E402
from criteria_check import verify_criteria  # noqa: E402
from damage_checks import run_damage_controls  # noqa: E402
from examples_check import verify_all_examples  # noqa: E402
from frontier_check import verify_j_frontier  # noqa: E402
from join_check import solve_join  # noqa: E402
from quick_check import run_quick_check  # noqa: E402
from regions import extract_regions  # noqa: E402
import starts  # noqa: E402
import tree_gen  # noqa: E402


def _unique(entries):
    data = dict(entries)
    if len(data) != len(entries):
        raise ValueError("Duplicate field in external certificate")
    return data


def _reject_token(token):
    raise ValueError("Expected an integer in the certificate, got " + token)


def _load_external_tree(path: Path) -> tuple[List[Dict[str, Any]], str]:
    if not path.is_file():
        raise SystemExit(f"FAIL: tree file not found: {path}")
    raw_file = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw_file)
    else:
        raw = raw_file
    data = json.loads(raw, object_pairs_hook=_unique,
                      parse_float=_reject_token, parse_constant=_reject_token)
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return data, sha256(canonical).hexdigest()


def run_full(tree_path: Path | None = None) -> Dict[str, Any]:
    t_total = time.perf_counter()
    summary: Dict[str, Any] = {"python": sys.version.split()[0], "stages": {}}

    # Stage 1: Independent starting-cone reconstruction
    t0 = time.perf_counter()
    ind_starts = starts.build_and_verify_starts()
    dt = time.perf_counter() - t0
    n_rays = sum(len(v) for v in ind_starts.values())
    print(f"[1/8] independent_starts: 11 cones, {n_rays} primitive rays, facet/ridge & PD/PSD certified ({dt:.2f}s)", flush=True)
    summary["stages"]["independent_starts"] = {"cones": len(ind_starts), "rays": n_rays, "seconds": round(dt, 3)}

    # Stage 2: Regenerate search tree (or load external tree) and verify roots against Stage 1
    t0 = time.perf_counter()
    if tree_path is None:
        trees, gen_stats, tree_sha = tree_gen.generate_trees()
        origin = "regenerated"
        expected_gen = (14404, 9861, 27691, 22583, 4532, 11)
        got_gen = (
            gen_stats["nodes"],
            gen_stats["branches"],
            gen_stats["pairs"],
            gen_stats["edges"],
            gen_stats["iso"],
            gen_stats["cycle"],
        )
        if got_gen != expected_gen:
            raise ValueError(f"Tree generation counts mismatch: got {got_gen}, expected {expected_gen}")
    else:
        trees, tree_sha = _load_external_tree(tree_path)
        origin = "external"
        gen_stats = {}
    # Independent root rejection gate (stops coherent W=w mutations even with matching digests).
    starts.verify_tree_roots(trees, ind_starts)
    dt = time.perf_counter() - t0
    print(
        f"[2/8] tree_{origin}: roots match independent starts; input-binding sha256={tree_sha[:16]}... "
        f"(note: digest binds identical input across stages; it is NOT a correctness proof) ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["tree_source"] = {"origin": origin, "binding_sha256": tree_sha, "gen_stats": gen_stats, "seconds": round(dt, 3)}

    # Stage 3: Separate tree verification + closed K regions (full line checks enabled)
    t0 = time.perf_counter()
    closed_res = extract_regions(trees, verify_lines=True, weak=False, expected_starts=ind_starts)
    c_cnt = closed_res["counts"]
    assert (c_cnt["nodes"], c_cnt["branch"], c_cnt["pairs"], c_cnt["children"], c_cnt["iso"], c_cnt["cycle"]) == (
        14404, 9861, 27691, 22583, 4532, 11
    ), c_cnt
    assert (c_cnt["ordinary regions"], c_cnt["cycle regions"]) == (128, 7), c_cnt
    dt = time.perf_counter() - t0
    print(
        f"[3/8] tree_verify_closed_K (lines=ON, bound={tree_sha[:12]}): "
        f"nodes={c_cnt['nodes']} branches={c_cnt['branch']} iso={c_cnt['iso']} cycle={c_cnt['cycle']} "
        f"links={c_cnt['children']} ordinary_regions={c_cnt['ordinary regions']} cycle_regions={c_cnt['cycle regions']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["tree_verify_closed_K"] = {"counts": c_cnt, "lines_verified": True, "binding_sha256": tree_sha, "seconds": round(dt, 3)}

    # Stage 4: Open K regions on identical bound tree bytes (full line checks ALSO enabled!)
    t0 = time.perf_counter()
    open_res = extract_regions(trees, verify_lines=True, weak=True, expected_starts=ind_starts)
    o_cnt = open_res["counts"]
    assert (o_cnt["nodes"], o_cnt["branch"], o_cnt["iso"], o_cnt["cycle"]) == (14404, 9861, 4532, 11), o_cnt
    assert (o_cnt["ordinary regions"], o_cnt["cycle regions"]) == (170, 7), o_cnt
    assert o_cnt["identified"] == 1016, o_cnt
    dt = time.perf_counter() - t0
    print(
        f"[4/8] tree_verify_open_K (lines=ON, bound={tree_sha[:12]}): "
        f"ordinary_identified={o_cnt['identified']} ordinary_regions={o_cnt['ordinary regions']} "
        f"cycle_regions={o_cnt['cycle regions']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["tree_verify_open_K"] = {"counts": o_cnt, "lines_verified": True, "binding_sha256": tree_sha, "seconds": round(dt, 3)}

    for counts, dims in ((c_cnt, [72, 49, 6, 1]), (o_cnt, [107, 56, 6, 1])):
        assert [counts[f"ordinary dimension {i}"] for i in range(1, 5)] == dims
    assert c_cnt["no single"] == 245

    # Stage 5: J = c + 2b branch split, 7 exceptions, and 11 cycle leaves
    t0 = time.perf_counter()
    j_res = verify_j_frontier(trees)
    dt = time.perf_counter() - t0
    print(
        f"[5/8] j_frontier_and_cycles: direct={j_res['direct_branches']} exceptions={j_res['exceptional_branches']} "
        f"total_branches={j_res['total_branches']} cycle_leaves={j_res['cycle_leaves']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["j_frontier_and_cycles"] = {**j_res, "seconds": round(dt, 3)}

    # Stage 6: Basis list orientation split + closed and open reference joins (both sides 0 and 1)
    t0 = time.perf_counter()
    blist = bases3()
    n_det_pos = sum(1 for T in blist if det3(T) == 1)
    n_det_neg = sum(1 for T in blist if det3(T) == -1)
    jc = solve_join(closed_res["pairs"], allow_distinct=False, include_both_sides=True, bases=blist, details=True)
    jo = solve_join(open_res["pairs"], allow_distinct=False, include_both_sides=True, bases=blist, details=True)
    assert jc["details"] == dict(ray=1840, smaller=1334, redundant=10, needed=975,
                                 opposite_roles=672, same=270, overlap=1170, different_at_sum=1048)
    assert jo["details"] == dict(ray=2988, smaller=1624, redundant=10, needed=1406,
                                 opposite_roles=1040, same=354, overlap=1900, different_at_sum=1396)
    assert jc["counts"] == {"sides": 270, "faces": 1440, "comparisons": 388800, "hits": 2488, "identity": 1580, "map": 908}, jc["counts"]
    assert jo["counts"] == {"sides": 354, "faces": 2072, "comparisons": 733488, "hits": 3650, "identity": 2342, "map": 1308}, jo["counts"]
    dt = time.perf_counter() - t0
    print(
        f"[6/8] basis_and_orientation_joins: bases={len(blist)} (det+1:{n_det_pos}, det-1:{n_det_neg}) | "
        f"closed={jc['counts']} | open={jo['counts']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["basis_and_orientation_joins"] = {
        "bases": len(blist),
        "det_pos": n_det_pos,
        "det_neg": n_det_neg,
        "details": {"closed": jc["details"], "open": jo["details"]},
        "closed": jc["counts"],
        "open": jo["counts"],
        "seconds": round(dt, 3),
    }

    # Stage 7: Equal-volume faces, coefficient-region vertices, open equality faces, and cycle cones
    t0 = time.perf_counter()
    crit = verify_criteria(open_res["pairs"], trees)
    dt = time.perf_counter() - t0
    print(
        f"[7/8] volume_faces_and_coefficients: vol_faces={crit['volume_faces_total']} "
        f"(iso={crit['volume_faces_isometric']}, noniso={crit['volume_faces_noniso']}, distinct_sets={crit['distinct_noniso_volume_sets']}) "
        f"vertices={crit['vertex_counts']} cells_one/three={crit['branch_minimum_cones_one']}/{crit['branch_minimum_cones_three']} "
        f"cycle_tight_three={crit['cycle_tight_three']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["volume_faces_and_coefficients"] = {**crit, "seconds": round(dt, 3)}

    # Stage 8: Literal lower examples, infinite families, two-minimum rules, and U2+V3 quick witness
    t0 = time.perf_counter()
    ex = verify_all_examples()
    qk = run_quick_check(verbose=False)
    dt = time.perf_counter() - t0
    print(
        f"[8/8] literal_examples_and_linear_rules: "
        f"cases={ex['three_min']['literal_cases']} pencils={ex['three_min']['pencils']} "
        f"exceptions={ex['three_min']['exceptions']} cycle_witnesses={ex['three_min']['cycle_witnesses']} "
        f"triples={ex['three_min']['triples']} cycle_grid={ex['uniform_families']['cycle_grid']['distinct']} "
        f"quick_23_lines={qk['line_counts_23']} ({dt:.2f}s)",
        flush=True,
    )
    summary["stages"]["literal_examples_and_linear_rules"] = {"examples": ex, "quick_23": qk, "seconds": round(dt, 3)}

    total_s = time.perf_counter() - t_total
    summary["total_seconds"] = round(total_s, 3)
    print(f"PASS full ({total_s:.2f}s, Python {summary['python']}, stdlib only, no files written)")
    print("SCOPE NOTE: finite computation verified; analytic reduction, omission bounds, and infinite-family proofs still require human reading.")
    return summary


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true", help="run only the small U2+V3 example at threshold 23")
    mode.add_argument("--damage", action="store_true", help="run in-memory negative controls (mutations)")
    mode.add_argument("--tree", type=Path, help="verify an external .json/.json.gz tree file without regenerating")
    ap.add_argument("--json-report", action="store_true", help="print compact JSON summary after stage output")
    args = ap.parse_args()

    if args.quick:
        res = run_quick_check(verbose=True)
    elif args.damage:
        res = run_damage_controls()
    else:
        res = run_full(tree_path=args.tree)

    if args.json_report:
        print("JSON_REPORT:", json.dumps(res, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
