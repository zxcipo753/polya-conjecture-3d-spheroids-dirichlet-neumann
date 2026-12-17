# Pólya's Conjecture for Dirichlet and Neumann Eigenvalues of All Three-Dimensional Spheroids

**Peiwei Wu** ([0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)) and **Qian Peng** ([0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485))  
Correspondence: [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)  
Version **v1.1.0** · 2026-12-17 · MIT

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification code](verify/) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/polya-conjecture-3d-spheroids-dirichlet-neumann)

## Result

Let $E(A,B,C)$ be a solid ellipsoid with $A\ge B\ge C>0$ and either $A=B$ (oblate) or $B=C$ (prolate), including the ball. For the Laplacian, counting multiplicities and starting the Neumann spectrum at $\mu_0=0$, the paper proves

$$
\lambda_k\ge\left(\frac{9\pi k}{2ABC}\right)^{2/3}\quad(k\ge1),\qquad
\mu_k\le\left(\frac{9\pi k}{2ABC}\right)^{2/3}\quad(k\ge0).
$$

Equivalently, at unit frequency on the dilated domain, the strict Dirichlet count is at most $2abc/(9\pi)$ and the inclusive Neumann count is at least that number. The theorem has no restriction on the axis ratio or index. The final remark gives only sufficient conditions for some triaxial Dirichlet counts; general triaxial ellipsoids remain open.

To our knowledge, these are the first proofs of the Neumann inequality for all three-dimensional prolate spheroids and all three-dimensional oblate spheroids. The paper gives a unified, self-contained proof of all four cases using an exact lifted Prüfer phase identity, one-sided variation of the inverse slope in the prolate case, and integer and rational certificates. It requires neither floating-point Airy enclosures nor external spectral tables.

Michaël Perreault previously announced both three-dimensional Dirichlet results: [prolate spheroids](https://doi.org/10.5281/zenodo.25026359) (December 9, 2026; revision 1.1 on December 11) and [oblate spheroids](https://doi.org/10.5281/zenodo.25262622) (December 16, 2026). See also his [four-dimensional prolate Dirichlet preprint](https://doi.org/10.5281/zenodo.25105974) (December 11, 2026). The proof here does not rely on those preprints.

## Reproduce the checks

From the repository root, use a POSIX shell, `clang++` with C++17, signed 128-bit integers and UBSan support, and Python 3.8 or newer with its standard library:

```sh
sh verify/verify.sh
```

Success means exit status `0` and a final line of `PASS spheroid checks`. The driver compiles into a temporary directory, enables nonrecovering undefined-behavior checks, runs the programs sequentially and cleans up. The compact oblate calculation takes most of the time. No input tables, downloaded data, third-party Python packages or floating-point special functions are needed.

| Source | Comparison | Paper |
| --- | --- | --- |
| [`phase.cpp`](verify/phase.cpp) | Prolate phase boxes and directed ray propagation | Appendix A |
| [`obphase.cpp`](verify/obphase.cpp) | Oblate phase to the right of the join; reuses `phase.cpp` | Appendix A |
| [`rows.cpp`](verify/rows.cpp) | Prolate row counts and Neumann transition | Appendices B–C |
| [`oblate.cpp`](verify/oblate.cpp) | Angular and radial form bounds for the compact oblate range | Appendices C–D |
| [`margins.py`](verify/margins.py) | Left-phase integral, flat oblate counts and 8,192 ratio intervals | Appendices C and E |
| [`verify.sh`](verify/verify.sh) | Compiler options, parameters and execution order | Appendix F |

The programs certify finite comparisons. In particular, `margins.py` checks the normalized upper error against $-70$ over all 8,192 strips before reporting success. The manuscript explains why these checks cover continuous parameter ranges and imply the eigenvalue inequalities. UBSan checks the executed arithmetic, not the analytic reductions.

To check the six source files against the SHA-256 table in Appendix F, run this from the repository root:

```sh
(cd verify && grep -E '^[0-9a-f]{64}  ' ../main.tex | shasum -a 256 -c -)
```

## Build and cite

Run `tectonic main.tex` from the repository root to rebuild `main.pdf`. The bibliography is included in the source. A first build may need to fetch TeX resources; building the paper is independent of running the checks.

For bibliographic metadata use [`CITATION.cff`](CITATION.cff). The publication record is described in [`.zenodo.json`](.zenodo.json).
