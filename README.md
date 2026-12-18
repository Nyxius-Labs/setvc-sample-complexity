# Asymptotic Characterization of Deterministic-Label Agnostic Sample Complexity via SET-VC

Brandon Yee (Boston University), Jacob Crainic (University of Florida). Nyx(ius) Labs.

Preprint, not peer reviewed. The paper is in `paper/main.tex` (compiled: `paper/main.pdf`).

## Abstract

On countable domains, agnostic sample complexity with deterministic labels is at most of order PERT-VC/eps^2 up to lower-order terms, where PERT-VC is the least VC dimension of a class approximating each concept up to boundedly many points. That bound would be tight if PERT-VC always equalled SET-VC, the set-shattering dimension that gives the lower bound. It does not: for every t, graphs of polynomials of degree at most t over finite fields form a class with SET-VC = 1 and PERT-VC = t+1, on which the PERT-VC bound is loose by a factor of order t. This answers a question of Ben-David et al. (2026), as does independent concurrent work (Anonymous, 2026). We show that SET-VC determines the coefficient of 1/eps^2 for every class on a countable domain and every delta < 1/3, with explicit constants. The upper bound rests on a packing lemma for distributions whose point masses are all small, and it extends to Borel-parametrised classes. Without such a condition, a class of Borel sets with SET-VC = VC = 1 has infinite sample complexity over universally measurable learners, in ZFC.

(Abridged and written in plain text; the full abstract is in the paper.)

## Contents

- `paper/main.tex`, `paper/arxiv.sty`, `paper/main.pdf`: the paper, one LaTeX file with the preprint style file. Build with `cd paper && tectonic main.tex` (or pdfLaTeX, three passes).
- `scripts/` holds the numerical checks cited in the paper (see `scripts/README.md`; Python 3 with numpy, scipy, mpmath, sympy). The paper calls them `checks/<script>.py` in the supplementary material; they are the files in `scripts/` here.
- `CITATION.cff`, `.zenodo.json`: citation and Zenodo metadata.

## Licence

Paper text and figures: CC BY 4.0 (`LICENSE`). Code in `scripts/`: MIT (`scripts/LICENSE`).

## Citation

Zenodo record: https://doi.org/10.5281/zenodo.25400146 (v1.0.0, deposited from the files in this repo). See `CITATION.cff`.
