# PC-6523 · Strict reduction of two-material absorption bounds

[Seven-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Log](log.md) · [Numerical controls](check_output.txt)

For a half-wave film at normal incidence, let the two inverse susceptibilities be ±A − iγ. We prove strict reduction at the first dyadic bisection for A ≥ 1/4 and γ > π/4. We compute the leading reduction coefficient for fixed A ≥ π as γ increases. For A ≥ 3/4 and γ ≥ 40π we give all bounds, finite and limiting, by a contraction. Every bisection level strictly improves the optimum in that region. After j levels the remaining gap is of order 4^(−j)/γ³ with explicit constants.

This concerns the specific quadratic relaxation in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006523/) and [Amaolo et al.](https://arxiv.org/abs/2307.00629v2). It does not determine the optimum over actual film layouts or settle all parameter choices. We treat both projection orders and use inverse susceptibility in the conservation equations.

## Checks

Use Python 3.10+ with assertions enabled and NumPy (reference version 2.5.5).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -I submission/check.py
OPENBLAS_NUM_THREADS=1 python3 -I submission/iteration.py
OPENBLAS_NUM_THREADS=1 python3 -I submission/levels.py
~~~

The first script checks the contraction constants exactly and rejects five changed constants. It also recomputes finite dual certificates and feasible amplitudes by direct matrix solves in both projection orders and checks the two variance integrals by Gauss quadrature. The second uses composite midpoint quadrature to evaluate the continuum contraction. Its scaled gaps multiply the difference by γ cubed. The third uses a separate Legendre collocation scheme covering both projection orders, seven finite levels and the limit. It tests the within-cell derivative estimates, successive reductions scaled by 4^j γ³, and both tail bounds. It also rejects three altered constants. These numerical outputs are controls. The continuum assertions and the error estimate for exact integration follow from the proof.

To rebuild the PDF with Pandoc and pdfLaTeX, run

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
