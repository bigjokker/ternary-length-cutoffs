# Verifying the length cutoffs

Each command below runs from the extracted directory. Python 3.10 or newer is sufficient. Use `python3` if needed. Leave assertions enabled. The reader uses the standard library, works offline and writes no files with the flags shown. The normal run constructs its own evidence in memory. A browser, mathematical software and a stored search tree are unnecessary.

## First five minutes

1. Run `python -I -B integrity.py` to compare the 23 listed files with [SHA256SUMS](SHA256SUMS). Extra files are ignored. If a file changed, compare with a fresh archive before investigating the mathematics.
2. Run `python -I -B check.py --quick` for Example 1.1. The inverse Gram matrix bounds the coordinates by Remark 1.2. Count both signs once. At squared length 23 one antipodal line of the first form gives **two vectors**, against zero for the second.
3. Run `python -I -B check.py` for the full computation. Read the eight stage lines and look for `PASS full`. The final scope note is expected. Allow roughly one to two minutes and 100 MiB on a typical recent desktop.
4. Run `python -I -B check.py --damage` for the negative controls. Allow about another minute. The last successful line begins `PASS damage_controls`.

Compare [expected_transcript.txt](expected_transcript.txt). Times, interpreter version, dictionary order and exception text can vary. A failed assertion, traceback escaping the program or nonzero exit status means that the run did not pass. Running with `-O` or `-OO` disables assertions and the driver refuses to proceed.

## Read the audit trail

Set K = a + b + c and J = c + 2b, where a ≤ b ≤ c are the successive squared minima of the reference form. The code stores a pair as (a,b,c,C,w,v,u,W,V,U). The capital C is the other third minimum, written d in the paper. Cross terms enter the polynomial with the listed coefficients, so the Gram matrix uses half those values. Open input means strictly below the cutoff and closed input means through it.

| Stage | What to inspect | A useful check |
| --- | --- | --- |
| 1 | [starts.py](starts.py) and Appendix A | The defining inequalities give 11 cones with 643 primitive rays counted across cones. The starting calculation checks facets, ridges, ranks and minors. |
| 2 | [tree_gen.py](tree_gen.py) | The regenerated roots must agree with stage 1. The printed digest identifies the common input for the two passes. |
| 3–4 | [regions.py](regions.py) | Reconstruct lines and links in both passes. Of 14,404 nodes, 9,861 branch, 4,532 certify isometry and 11 are cycles. The closed pass keeps 128 ordinary regions plus 7 cycle regions. The open pass keeps 170 plus 7. |
| 5 | [frontier_check.py](frontier_check.py) | For J, inspect the 7 exceptions alongside the 9,854 direct bounds and the 11 cycle leaves. |
| 6 | [join_check.py](join_check.py) and [core.py](core.py) | Try 3,480 unimodular basis changes, half of each determinant sign. Allow either member as reference. All 2,488 closed and 3,650 open intersections admit a map for each intersection that identifies the proposed partners throughout it. |
| 7 | [criteria_check.py](criteria_check.py) | At equal volume, 20 of the 31 maximal faces admit a uniform isometry. Account for repetitions among the other 11. Check the four coefficient regions and their endpoint restrictions. |
| 8 | [examples_check.py](examples_check.py) and [quick_check.py](quick_check.py) | Compare the displayed pencils, exceptions, triples and sample values from the sharpness families with direct enumeration. |

For a closer look run `python -I -B check.py --json-report`. The last line starts with `JSON_REPORT:`. In `stages.basis_and_orientation_joins.details`, `smaller` counts intersections whose image in the two form-coordinate spaces has smaller dimension than the selected source face. The counts are 1,334 closed and 1,624 open. In ten hits per pass the cone of coefficients even has higher dimension than the number of source face rays. Different coefficients can describe the same point. The partner maps are checked on generators.

## Ways to challenge the result

Start with the worked example. In the first form replace a vector by its negative. You should preserve its value and count one more vector on the same line. Next follow one of the seven exceptional branches with Section 5. Compare the two endpoint ellipsoids before looking at the rest of the tree.

[damage_checks.py](damage_checks.py) changes one hypothesis at a time in memory. The tests alter a starting inequality even in the regenerated roots, delete a cycle, corrupt internal links and maps, drop reference choices and determinant signs, weaken a cutoff, switch endpoint conventions and admit a determinant-two matrix. The deliberately smaller cutoff a/2 + b + c exposes a triple. Assertions specific to the ordinary regions at K apply in both passes at K.

For an independent implementation producing the same tree format, `python -I -B check.py --tree PATH` replaces only the generation step with a supplied JSON or gzipped JSON file. This optional mode requires a trusted local input. Use the default run to reproduce the publication.

## Where human review matters

Read Section 9 and Table 9.1 with the theorem you want to check. In particular, inspect the integral greedy basis argument, the finite-window omission bounds, the cycle calculation, the bound on the entries of a change of reduced basis, and the passage from the explicit families to sharp suprema. The software checks the finite computations and samples the families. Those arguments still require mathematical review.

## Source and provenance

The author wrote [the driver](check.py), the starting-cone calculation, the quick example, the damage controls and [the integrity helper](integrity.py) for this distribution with AI assistance. The remaining seven modules adapt the author's earlier unpublished programs for the same computation. The generation and verification routines use separate implementations of exact cone cuts. They share conventions and some arithmetic. Review the integer formulas alongside the paper.

To rebuild the [PDF](paper.pdf), copy [paper.tex](paper.tex) to a working directory and run `tectonic paper.tex`. The reference build used Tectonic 0.17 with cached TeX resources and `SOURCE_DATE_EPOCH=1798156800`. An initial build with a fresh installation may download TeX resources. The PDF is included so the mathematical checks can run offline without TeX.
