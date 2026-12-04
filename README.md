# Power-Tower Self-Generating Numbers in Arbitrary Bases

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24805548.svg)](https://doi.org/10.5281/zenodo.24805548)

This repository accompanies Jeongbin Yun's manuscript *Power-Tower Self-Generating Numbers in Arbitrary Bases: Algebraic Classifications, Infinite Families, and Probabilistic Finiteness*. It studies integers equal to the right-associative power towers formed by their own base-$B$ digits, using the convention $0^0=1$.

## Citation

```bibtex
@misc{yun2026powertower,
  author = {Yun, Jeongbin},
  title = {Power-Tower Self-Generating Numbers in Arbitrary Bases:
           Algebraic Classifications, Infinite Families, and Probabilistic Finiteness},
  year = {2026},
  publisher = {Zenodo},
  note = {Preprint, version v1},
  doi = {10.5281/zenodo.24805548},
  url = {https://doi.org/10.5281/zenodo.24805548}
}
```

## Results

- Pure solutions use only digits at least 2. The paper classifies all two-digit pure solutions, constructs infinitely many examples at each length when the base can vary, and classifies the three-digit cases with an odd second digit or a square first digit.
- Through base 16, the only nontrivial pure solutions are `24` in base 6 and `33` in base 8. Through base 36, there are no pure solutions of length three or greater.
- Absorptive solutions have a pure active prefix and a remaining tower that evaluates to 1. In base 10, the exhaustive search over active exponents $E_2\le 10^{1000}$ finds exactly one solution, $5^{2^{4^3}}$.
- A stationary Benford and tail-absorption model gives a finite expectation. Finiteness of the actual absorptive solutions in each fixed base remains a conjecture.

## Reproduce the computations

Use Python 3.10 or later and run this command from the repository root. The scripts use the standard library and require no downloads or external data.

```sh
python scripts/verify_all.py
```

The script checks the binomial examples, the pure searches and pruning counts, the reverse searches, all rows of Table 1, the extended base-10 search, and the reported digits and numerical model bounds. It compares the search results against explicit expected values with enabled assertions. Success ends with `All assertions passed.`

The pure searches prune with exact integer powers. The absorptive search enumerates every active suffix within the exponent cutoff and determines candidate digit counts and prefixes with outward-rounded integer log intervals. It tests equality at exact boundaries by prime valuations. A tail evaluates to 1 if its first digit is 1 or the remaining suffix starts with an odd run of zeros. Trailing decimal digits are computed by modular exponentiation. The verifier uses adaptive precision and independently reproduces the finite results of the manuscript's interval computation.

## Build the manuscript

Use a TeX distribution with pdfLaTeX and the packages listed in `paper/main.tex`.

```sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The second pass resolves citations and cross-references. The manuscript uses an inline bibliography and requires only `main.tex` for the arXiv source archive. The PDF is for local review.

The repository includes the MIT license in `LICENSE`.
