# Periodic disks in the elliptic sawtooth map

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25363353.svg)](https://doi.org/10.5281/zenodo.25363353) · [CC BY 4.0](LICENSE)

**Keywords** · Sawtooth map, Piecewise rotations, Christoffel words, Euler's totient function, Dynamical systems, Piecewise isometries, Periodic islands, Outer length billiards, Mellin transform, Riemann hypothesis

[Paper (PDF)](outer-sawtooth-disks.pdf) · [LaTeX source](outer-sawtooth-disks.tex) · [Verification files](anc/README.md)

## Abstract

For every elliptic parameter of the sawtooth map I give periodic disks covering at least π/4 of the torus. A family indexed by reduced fractions has an exact area sum. Its limiting fraction at either end of the parameter interval, using the smaller of two complementary angles, is L = 3 log 2 − π²/8. A second family raises the lower limit above L + 0.00035148. Along sequences of angles t tending to zero the first sum exceeds L by at least 0.00262289 t<sup>3/2</sup> and along others falls short by at least as much. An upper bound for the absolute error of order t<sup>3/2 − δ</sup> for every δ &gt; 0 is equivalent to the Riemann hypothesis. The proof uses the real coordinates of the centres in a different order from the one in which the map visits them.

## Main results

**Theorem 1.** Write D = 2 + 2 cos ε with 0 &lt; ε &lt; π, and put t = min(ε, π − ε). The normalized area I(ε) of the periodic disks is at least F(t), where φ is Euler’s totient function and φ(1) = 1.

F(t) = (π/2) sin²(t/2) tan(t/2) ∑<sub>Nt &lt; π</sub> Nφ(N) cot²(Nt/2).

The sum satisfies F(t) ≥ π/4, with equality only at ε = π/2. As t decreases to zero, F(t) tends to L = 3 log 2 − π²/8.

**Theorem 2.** At each end of the elliptic interval the lower limit of I(ε) exceeds L + 0.00035148. The extra area comes from a second family of disks at the same reduced slopes.

**Theorem 3.** The first sum F(t) exceeds L by at least 0.00262289 t<sup>3/2</sup> along some sequences tending to zero and falls short by at least as much along others. The estimates F(t) − L = O<sub>δ</sub>(t<sup>3/2 − δ</sup>) for every δ &gt; 0 are equivalent to the Riemann hypothesis.

## Reproducing the verification

The checks ran with Python 3.14.2 and assertions enabled. Start at the repository root.

~~~sh
python -m pip install python-flint==0.9.0 sympy==1.14.0
cd anc
python -B verify.py
~~~

A successful run ends with `Checks completed.` The program checks 686 disk profiles, the uniform lower bound and the first oscillation coefficient. For the second family it checks 3,143 boxes and 67 individual expanded words. On the 440 × 440 grid, 25,641 cells contribute to a lower sum of about 0.000351489677626. The separate finite orbit experiment in Section 7 is optional. Its CPU and GPU commands are in the [verification guide](anc/README.md).

## Building the paper

Run pdfLaTeX twice from the repository root. The release build used TeX Live 2025.

~~~sh
pdflatex -no-shell-escape -halt-on-error outer-sawtooth-disks.tex
pdflatex -no-shell-escape -halt-on-error outer-sawtooth-disks.tex
~~~

## Repository contents

| File | Contents |
| --- | --- |
| [outer-sawtooth-disks.pdf](outer-sawtooth-disks.pdf) · [outer-sawtooth-disks.tex](outer-sawtooth-disks.tex) | Deposited manuscript and complete LaTeX source |
| [anc/README.md](anc/README.md) | Verification instructions and dependencies |
| [verify.py](anc/verify.py) | Runs the checks in the paper |
| [charts.py](anc/charts.py) | The rotation coordinates and the two choices of section |
| [islands.py](anc/islands.py) | Disk radii, the uniform bound, the longer words, the area sum and the Mellin calculation |
| [census.py](anc/census.py) | Optional numerical comparison of finite orbit samples |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25363353).

~~~bibtex
@misc{duncan2026outersawtoothdisks,
  author       = {Duncan, Daniel},
  title        = {{Periodic disks in the elliptic sawtooth map}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25363353},
  url          = {https://doi.org/10.5281/zenodo.25363353},
  keywords     = {Sawtooth map, Piecewise rotations, Christoffel words, Euler's totient function, Dynamical systems, Piecewise isometries, Periodic islands, Outer length billiards, Mellin transform, Riemann hypothesis},
  copyright    = {Creative Commons Attribution 4.0 International}
}
~~~

## Related work by the author

- [Escaping orbits in polygonal outer length billiards](https://github.com/Vexpatrix/outer-polygonal-escape)
- [Escape and coexistence in outer length billiards](https://github.com/Vexpatrix/outer-escape-threshold)
