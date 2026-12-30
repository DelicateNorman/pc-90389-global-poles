# An attenuation bound for every pulsar array

A partial result for [PC-90389](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388) by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

Read [proof.pdf](proof.pdf) or [proof.md](proof.md). For every array, one sky is exponentially weak at every distinct pair. This raises the lower bound on the liminf of the optimal attenuation exponent to above 0.0605. Existence of the limit remains unresolved.

## Reproduction

The theorem is analytic. These optional tests exercise its numerical inequalities and identities. We used Python 3.12.3 with SymPy 1.14.0, NumPy 2.6.0 and SciPy 1.18.1.

```sh
python3 -B check.py
OPENBLAS_NUM_THREADS=1 python3 -B audit.py
```

Compare [check_output.txt](check_output.txt). In [check.py](check.py) all comparisons use exact rational arithmetic, integer square roots, or polynomial algebra. The decimal displays are for readability. The logarithm bounds use the positive odd-power series for twice the inverse hyperbolic tangent, bounding the tail by a geometric series. The script checks the rank budget at both extremes of the core fraction, the Chebyshev overlap and separated-pair bounds, the Jacobi identities and exact bivariate pole cancellation. Negative tests remove residue terms and invalidate parameter margins.

The independent [audit.py](audit.py) uses Gaussian quadrature and equally spaced azimuths for the real physical response and the complex approximant. It checks for residual harmonic moments above a chosen degree in five examples, detects the effect of omitting each endpoint correction, tests the convolution band and probes arrays with and without clustering. These finite tests do not certify an asymptotic threshold.

Run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler to rebuild the PDF. See [log.md](log.md) and [selected timestamped events](actions.jsonl) for development and corrections. The paper supersedes all earlier trial constants and draft formulas.
