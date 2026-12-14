# Unit triangles in planar sets of least diameter

**Erdős Problem #99 remains open.** These AI-assisted drafts propose partial results. They have **not received independent human peer review**. The Python scripts check finite arithmetic and examples. The weak limits, geometric arguments and assertions for all sufficiently large sizes require mathematical review.

**Anonymous · December 2026**  
[Main note (40 pages)](papers/erdos99.pdf) · [Fixed-size supplement (7 pages)](papers/fixed-n.pdf) · [Verification guide](verification.md) · [Citation](CITATION.cff)

## The question

Let $D_n$ be the least diameter of $n$ points in the plane with all pairwise distances at least one. [Erdős asked](https://www.erdosproblems.com/99) whether **every** minimizer contains a unit equilateral triangle for all sufficiently large $n$.

Call a size **good** if every minimizer contains such a triangle. A size is **bad** if at least one minimizer avoids it. Throughout, $R=D_n/2$.

## What the drafts claim

### 1. A single outer polygon

[Theorem 7.1](papers/erdos99.pdf#page=15) concerns sufficiently large bad sizes. Among triangle-free minimizers, choose one with the fewest pairs at distance $1$ or $D_n$ in total. Its only unit pairs are the sides of a convex $q$-gon satisfying

$$
q \le \pi D_n \le \sqrt{q^2+\pi^2}.
$$

Every vertex is a diameter endpoint. The sides and the $q-2$ to $q$ diameter bars form an infinitesimally rigid framework. The other $n-q$ points are at depth at least $\sqrt{3}/2$ from every supporting line, and each distance involving one of them is strictly between $1$ and $D_n$. The choice of representative matters for this strictness.

Sections 4–5 address the alternative in which rhombi fill a disk in the limit. [Appendix D](papers/erdos99.pdf#page=38) gives a second way to derive the crossing contradiction by cutting the finite strips on an inner circle. Section 7 then treats the layer outside the large cell.

### 2. A positive lower density of good sizes

[Theorem 8.1](papers/erdos99.pdf#page=22) uses the polygon conclusion of Theorem 7.1. For the set $\mathcal G$ of good sizes it claims

$$
\liminf_{N\to\infty}\frac{|\mathcal G\cap[2,N]|}{N}
\ge 1-\sqrt{1-\left(1/\pi-1+\sqrt{3}/2\right)^2}
= 0.01713658076\ldots
$$

This exceeds **1.71%**. The argument also gives arbitrarily long intervals of consecutive good sizes. It does not establish that the natural density exists.

The key comparison starts at the last bad size with a given label $q=\lfloor\pi D_n\rfloor$. A zigzag row adds points while keeping the comparison diameter below $(q+1)/\pi$. The intervening sizes must be good. This is where the positive proportion enters, even though the initial packing bounds overlap.

### 3. What can obstruct contraction at fixed size

[Theorem 1.1 and Corollary 1.2](papers/fixed-n.pdf) test a reflection of one hull vertex together with displacements of the interior points. At a putative global minimum as above, **each** hull vertex must admit a directed path through interior points to a distant hull vertex. Otherwise the diameter can be decreased at the same $n$.

Choosing **one vertex of small exterior turn** gives, for every fixed $\lambda>1$, at least

$$
(1-1/\lambda-o(1))R
$$

distinct interior pairs at distances in $(1,1+\lambda/R^2]$ along its path. These pairs need not be consecutive. Paths from different vertices may share edges.

[Sections 2–3 of the supplement](papers/fixed-n.pdf#page=3) construct examples that block replacement of the $q$ vertices in a thin annulus of width $O(1/R)$ and outer radius at most $R$ while the interior stays fixed. The examples fall short of the lattice population benchmark by $\Theta(q)$. They cannot be global minimizers. The open step is to exclude such small slacks at optimal population or to rearrange the boundary and interior together.

## Quick start

Run these commands from the repository root with Python 3.10 or later. Both scripts use only the standard library. The `-I` flag ignores Python environment variables, including `PYTHONOPTIMIZE`. Keep assertions enabled.

```sh
python -I scripts/audit_checks.py
python -I scripts/fixed_checks.py
```

Use `python3` if that is the local name for Python 3. Compare with the [main check output](checks/audit_checks.txt) and [supplement output](checks/fixed_checks.txt). Both commands should exit with status zero. Small floating-point differences can occur across platforms.

### Build the papers

The sources are [erdos99.tex](papers/erdos99.tex) and [fixed-n.tex](papers/fixed-n.tex). All figures are drawn in TikZ and the references are included in the sources. Pick one of the two builds below, starting at the repository root with a fresh output directory. Both leave the supplied PDFs untouched.

With TeX Live and `latexmk`, including the packages listed in the [verification guide](verification.md), run

```sh
mkdir build
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build papers/erdos99.tex papers/fixed-n.tex
```

With [Tectonic](https://tectonic-typesetting.github.io/), run

```sh
mkdir build
tectonic --outdir build papers/erdos99.tex
tectonic --outdir build papers/fixed-n.tex
```

Tectonic may fetch TeX resources on the first run. The [verification guide](verification.md) gives the commands for direct pdfLaTeX builds, the tested versions and the scope of each check.

## Where review would help

The compactness and boundary arguments in Sections 4–5, the finite-circle alternative in Appendix D, and the comparison packing in Lemma 7.4 are particularly useful places to check. The density calculation can be read separately under the polygon hypothesis. [Section 9](papers/erdos99.pdf#page=25) tests the arguments against rhombic grids, nonconvex boundary walks, strip crossings and interior points with arbitrarily small slack.

For a correction, please identify the paper and theorem or equation, the first implication in doubt, and any missing hypothesis or counterexample. A small configuration is useful even if it only tests a lemma.

## Sources and related work

- Paul Erdős, [Some problems in number theory, combinatorics and combinatorial geometry](https://mathematica-pannonica.ttk.pte.hu/articles/mp05-2/mp05-2-261-269.pdf#page=8), *Mathematica Pannonica* **5** (1994), 261–269, especially p. 268. See also [Some of my favourite problems in number theory, combinatorics, and geometry](https://doi.org/10.11606/resimeusp.v2i2.74798), *Resenhas* **2** (1995), 165–186.
- N. Oler, [An inequality in the geometry of numbers](https://doi.org/10.1007/BF02559533), *Acta Mathematica* **105** (1961), 19–48. Section 8 includes the packing estimate needed here for a unit-sided hull.
- Archit Das, [Stress, rigidity and rhombic reductions for an Erdos minimum-diameter problem (Problem #99)](https://zenodo.org/records/22768362), preprint (2026). This develops the equilibrium and contact-graph approach.
- [Cinna Davis](https://itsdavis.com/) and contributors, [Erdős Problem 99 project](https://github.com/1337isnot1337/erdos-99) and [project overview](https://itsdavis.com/projects/all/erdos-99/). The papers cite [revision e5ca7c87d9d4](https://github.com/1337isnot1337/erdos-99/tree/e5ca7c87d9d48bb0ccc9a7ff820f5ce2fefc6902), including the [five-sector example](https://github.com/1337isnot1337/erdos-99/blob/e5ca7c87d9d48bb0ccc9a7ff820f5ce2fefc6902/docs/theory/01-local-structure.md#L1147-L1304) and [fan-flip analysis](https://github.com/1337isnot1337/erdos-99/blob/e5ca7c87d9d48bb0ccc9a7ff820f5ce2fefc6902/docs/reports/target_c_fan_flip_isolate_escape_2026-10-02.md).

## Attribution and reuse

OpenAI Codex (GPT-6.3 Astra) assisted with developing the arguments, drafting the papers, writing the verification scripts and preparing this package. The drafts are attributed to **Anonymous**. Please cite the relevant title and theorem number. [CITATION.cff](CITATION.cff) identifies the main note as the preferred citation and lists the supplement separately.

The papers and documentation use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The verification scripts use the [MIT License](LICENSES/MIT.txt). See [LICENSE](LICENSE) for the scope of each license.
