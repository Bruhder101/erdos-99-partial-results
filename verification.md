# Erdős Problem #99 | Verification guide

**Status.** The [paper](papers/erdos99.pdf) gives proposed proofs of a structural reduction and a positive lower density. The [fixed-size supplement](papers/fixed-n.pdf) gives a necessary condition on the interior. The assertion for every sufficiently large size remains open in this work. These AI-assisted drafts have not received independent human peer review. The [recorded checks](#reproducing-the-finite-checks) address finite calculations.

Let $D_n$ be the minimum diameter of $n$ planar points at mutual distances at least one. Write $R=D_n/2$ and $a=\sqrt3/2$. A size is **good** if every minimizer has a unit equilateral triangle. At a **bad** size at least one minimizer avoids all such triangles.

## [Theorem 7.1](papers/erdos99.pdf#page=15) · Main note, pp. 15–21

At a sufficiently large bad size, choose a triangle-free minimizer with the fewest pairs at distance one or $D_n$. Its only unit pairs are the sides of a convex $q$-gon. All vertices are diameter endpoints. The sides and the $q-2\le h\le q$ diameter bars together are infinitesimally rigid. The remaining sites are strictly free at depth at least $a$. Moreover

$$
q\le\pi D_n\le\sqrt{q^2+\pi^2}.
$$

The minimum-pair choice matters for the assertion about interior contacts.

* **Face count.** On the $61^\circ$ grid the directional inequality gives equality and the ordinary face excess is zero. Appendix A handles the finite reduction. Completing missing hull edges accounts separately for pockets. The exclusion of a disk filled with rhombi uses the signed boundary counts in Sections 4–5. The absence of three mutually crossing strips by itself cannot exclude the grid, sun or chain.
* **Section 5.3, pp. 12–14.** The occupation measure is bounded by a constant times area. Almost every nonconstant path spends zero parameter time on the boundary. Each interior component of parameter length $\ell$ and speed parameter $L$ contributes at least $\min(\delta,L\ell)$ in the boundary layer of width $\delta$. Dividing by $\delta$ and applying monotone convergence gives finite mean component count. Thus almost every path splits at finitely many junctions and the signed endpoints telescope. The analogous disk estimate gives atomless endpoints. Nonalternation within a family then forces the reflection pairing. Appendix D, pp. 38–39, recovers the crossing contradiction by cutting finite strips on inner circles.
* **Last layer.** After Section 6 gives a large cell, coincident boundaries give the polygon. For disjoint boundaries, Lemmas 7.3–7.4 use opposite arcs and repack the nonempty layer at strictly smaller diameter. That argument needs sites in the layer to replace.

## [Theorem 8.1](papers/erdos99.pdf#page=22) · Main note, pp. 22–24

For the set $\mathcal G$ of good sizes, the claimed lower natural density is

$$
\liminf_{N\to\infty}\frac{|\mathcal G\cap[2,N]|}{N}
\ \ge\ 1-\sqrt{1-(1/\pi-1+a)^2}
\ =\ 0.01713658076\ldots .
$$

The density statement uses Theorem 7.1. The bands for $q=\lfloor\pi D_n\rfloor$ overlap. Each label accounts for at most $q/2+O(1)$ bad sizes. Starting at its **last** bad size, a zigzag on less than a semicircle adds $\lfloor cq\rfloor$ sites while keeping the comparison diameter below $(q+1)/\pi$. Monotonicity forces every intervening size to retain the label and hence be good. These intervals are disjoint. The proportion is at least $c/(1/2+c)$ in the limit, with $c$ approaching $\tfrac12((1-(1/\pi-1+a)^2)^{-1/2}-1)$. This uses neither lattice optimality nor average jumps. Comparison packings may contain unit triangles.

## [Theorem 1.1 and Corollary 1.2](papers/fixed-n.pdf) · Supplement, pp. 1–7

At a putative minimum, each hull vertex $p$ must admit a directed path through interior sites to a hull vertex at distance at least $(1-o(1))R$. Otherwise reflecting $p$ and displacing the interior sites by different amounts would give a strict improvement. The total path cost is at most the reflection distance $s_p=2\sin(\tau_p/2)$, where $\tau_p$ is the exterior turn. Each step costs at least its distance minus one.

Since $\sum_p s_p\le 2\pi$, one may choose a vertex with $s_p\le 2\pi/q=(1+o(1))/R$. Its path has at least $(1-o(1))R$ steps. At most $(1+o(1))R/\lambda$ of them can have length greater than $1+\lambda/R^2$. Discarding the first and last steps leaves at least $(1-1/\lambda-o(1))R$ distinct interior pairs in $(1,1+\lambda/R^2]$ for every fixed $\lambda>1$. The counted pairs need not be consecutive. Paths from different vertices may share edges.

The [example in Sections 2–3](papers/fixed-n.pdf#page=3) admits these paths and blocks replacement in an annulus of width $O(1/R)$ and outer radius at most $R$ with the interior fixed. It has a population shortfall of order $q$ against the lattice benchmark, so it cannot be optimal. The area assigned to deleted hull vertices does not locate legal replacement sites. Excluding these small slacks using global minimality, or finding a joint rearrangement, remains unresolved.

## Reproducing the finite checks

The [quick start](README.md#quick-start) runs both programs from the package root. The following runs were made on 14 December 2026 under CPython 3.10.22 and CPython 3.13.18 with `__debug__ == True` and `sys.flags.optimize == 0`. Both scripts exited with code 0 and empty standard error on both interpreters. The full standard output matched across versions after normalizing line endings.

| Program | Scope | Output |
| --- | --- | --- |
| [audit_checks.py](scripts/audit_checks.py) | Rational margins, six angular systems, 7,420 cyclic words, a rank calculation modulo 11 and a 12-site competitor. Floating-point tests cover 13 grids, suns or chains and nine circular truncations. | [29 lines](checks/audit_checks.txt) |
| [fixed_checks.py](scripts/fixed_checks.py) | Floating-point tests of separations, one excluded-arc estimate and directed paths from every vertex in the explicit collar construction for $q=101,201,401,801,1201$. | [5 lines](checks/fixed_checks.txt) |

The rational calculation brackets the numerical constant between `0.01713658076397` and `0.01713658076398`. It checks the arithmetic after the geometric derivation. The cyclic words test finite instances of the order argument in Appendix A. The supplement script checks constructed paths and reports the shortest of those paths by step count. It does not optimize over all paths, fill the inner disk or prove that all proposed rings are impossible.

Neither program certifies a limiting argument, a threshold for $n$, global minimality, or the truth of either main theorem. Small differences in floating-point output are possible on other platforms. Both programs refuse to run with Python optimization enabled.

## Rebuilding the PDFs

All mathematical text, figures and references are in the [main LaTeX file](papers/erdos99.tex) and [supplement LaTeX file](papers/fixed-n.tex). The sources use the standard `article` class, T1 font encoding, Latin Modern, `microtype`, `geometry`, `amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `enumitem`, `fancyhdr`, `xcolor`, TikZ/PGF, `hyperref` and `bookmark`. There is no separate bibliography or external figure generation step.

The [README](README.md#build-the-papers) gives two tested commands for automatic reruns. For direct pdfLaTeX, start in the repository root, create a fresh output directory and run each source twice to resolve its references.

```sh
mkdir build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build papers/erdos99.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build papers/erdos99.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build papers/fixed-n.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build papers/fixed-n.tex
```

### Observed output

| Engine or driver | Main note | Supplement |
| --- | --- | --- |
| Tectonic 0.17.0, supplied PDFs | 40 pages, 318,368 bytes | 7 pages, 81,610 bytes |
| pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026 | 40 pages, 561,037 bytes | 7 pages, 247,317 bytes |
| latexmk 4.90 with the same pdfTeX | 40 pages, 561,037 bytes | 7 pages, 247,317 bytes |

The final TeX logs contained no warnings, missing characters, unresolved references or overfull or underfull boxes. The direct pdfLaTeX and latexmk builds matched byte for byte. The final pdfLaTeX output lines were

```text
Output written on build/erdos99.pdf (40 pages, 561037 bytes).
Output written on build/fixed-n.pdf (7 pages, 247317 bytes).
```

A clean Tectonic rebuild reproduced the distributed PDFs byte for byte with the same cached TeX resources (LaTeX2e 2021-11-15, patch 1) and `SOURCE_DATE_EPOCH=1797206400`, corresponding to 14 December 2026 at 00:00 UTC. The pdfTeX tests also set `FORCE_SOURCE_DATE=1`. These settings fix the build date. Changes in engine, fonts or resource versions can still change the PDF bytes and pagination. Page references in this guide refer to the supplied PDFs.

The following SHA-256 digests identify the supplied files.

```text
9404e658c26932e3a70b7f02428a39247a3d758cc2d88c53217d24f92a45baba  papers/erdos99.pdf
fae5410af2ce334266353e4e6001732a77fee814f5d8b48ed373e1cda63787d5  papers/fixed-n.pdf
```
