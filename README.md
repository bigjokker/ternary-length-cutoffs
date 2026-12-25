# Sharp length cutoffs for ternary lattices

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25620598.svg)](https://doi.org/10.5281/zenodo.25620598)

**bigjokker · Computer-assisted research preprint · Version 1.0.0 · 25 December 2026**

[Read the paper](paper.pdf) · [Check the results](VERIFY.md) · [TeX source](paper.tex) · [Cite this edition](CITATION.cff)

How far down the list of squared vector lengths must you read to identify a three-dimensional lattice?

## A pair you can check

Consider the forms

```text
f = 6x² + 7y² + 9z² + 2xy +  xz + 4yz
g = 6x² + 7y² + 9z² +  xy + 4xz −  yz
```

Both have Gram determinant 1381/4. Each represents exactly eleven positive values below 23, each twice. At 23 the first has the vectors ±(1, −1, −1) and the second has none. You can see why the last value matters even when the covolume is known.

Extract the archive, open a terminal in the folder containing `check.py`, and run

```sh
python -I -B check.py --quick
```

This prints the complete example, including the bounds on the integer coordinates. Use Python 3.10 or later. The reader uses only the standard library. On systems where the interpreter is called `python3`, use that name in each command.

## Main results

Take a positive definite real lattice of rank three. Write **a ≤ b ≤ c** for its successive **squared** minima and **K = a + b + c**. Count every nonzero vector, including both signs. “Through” includes the endpoint. “Below” excludes it. When a pair has two different cutoffs, compare at the smaller one.

| Length information | Conclusion |
| --- | --- |
| Through 7c/2 | A single isometry class |
| Through 3c with covolume given | A single isometry class |
| Through 3c without covolume | At most two classes, related in the ambiguous case by a triangle reversal |
| Through c + 2b | A list of all possible nonisometric pairs |
| Below K | Each class has at most one partner |
| Below K with covolume given | Three pencils and two rays describe all ambiguities |
| Below 11K/10 with covolume given | A single class, with sharp multiplier 11/10 |

The first two upper bounds are due to Schiemann. The paper gives sharpness examples, an exact computational proof of the upper bounds, and criteria for general linear cutoffs. In ordinary radius units relative to the third successive minimum, the identification suprema are √(7/2) without covolume and √3 with it. Neither is attained. Section 1 describes the relation to earlier work. We make no claim of priority.

## Full verification

```sh
python -I -B integrity.py
python -I -B check.py
python -I -B check.py --damage
```

The first command checks the listed files. The second rebuilds the finite certificate from the defining inequalities. Expect eight stages ending in `PASS full`. The third tests whether the reader detects specific errors. Allow a few minutes for both runs. Compare [the expected output](expected_transcript.txt) and read [the verification guide](VERIFY.md). Section 9 maps the statements to the computations and the mathematical arguments that need human review.

## Authorship and reuse

Please cite bigjokker, *Sharp length cutoffs for ternary lattices*, version 1.0.0 (2026). The author used AI assistance in the research, proofs, programming, testing, writing and internal review. This edition has no independent human referee report.

The [licenses](LICENSE.md) cover the Python code under MIT and the paper, source, documentation and expected output under CC BY 4.0.
