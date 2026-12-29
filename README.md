# Line breaks in a four-corner Poisson model of EUV lithography

**Peiwei Wu and Qian Peng** · December 28, 2026 · v1.0.1

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

Correspondence goes to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

## What the bound measures

Independent Poisson counts of mean $\lambda>0$ sit at the corners of a $W\times H$ array. A pixel fails when its four counts sum to at most the integer threshold $t\ge 0$. A break $B$ is a path of failed pixels from the left side to the right side using shared edges. The model is a mathematical surrogate for EUV photon shot noise. It provides no calibration to exposure dose, resist response or wafer yield.

Set $A=2(W+1)$, $L=2W-3$ and $q=\Pr\{\operatorname{Pois}(\lambda)\le t\}$. For $W\ge 3$ and $H\ge 1$, the signed inclusion–exclusion counts at footprint sizes $A$ through $A+3$ are

$$
\bigl(H,\ 0,\ 2(H-1)(W-2),\ -2(H-1)(W-1)\bigr).
$$

Equation (2) defines $T$ by adding straight rows and paths that change rows once, then subtracting the intersections of consecutive entries in each ordered list. At $t=0$, a set covering $s$ corners has weight $q^s$. At positive thresholds the individual weights in (1) matter even for equal footprint sizes.

When $2^W q^2<1$, Theorem 1 gives $T\ge 0$ and

$$
\left|\Pr(B)-(1-e^{-T})\right|
\le Hq^{A+4}\left(2^{2W}+\frac{2^{3W}}{1-2^Wq^2}+3L^2\right).
$$

The bound controls absolute error. For very long strips its right side can exceed one. Proposition 4 shows that the exponent $A+4$ is sharp in general for this approximation.

## Lean 4 companion

The companion archive `Euv-lean4-e2e-v101.tar.gz` contains the proofs of Theorem 1, Lemmas 2 and 3, and Proposition 4. Start with `SCOPE.md` for the correspondence between the paper and `Euv.lean`. The proofs include the equality between the finite calculation that pools counts above the threshold and the iterated sums over independent Poisson counts.

The finite enumerations, transfer calculation, polynomial table and numerical intervals in Section 6 are separate Python checks. The Lean proofs do not use their output.

## Reproduce the finite checks

Run from the repository root with Python 3.9 or later. The verifier uses only the standard library and needs no network access or input files. Keep assertions enabled.

```sh
python3 -I -B verify.py
```

A successful run exits with status 0 and ends with `PASS: all offline finite checks`.

| Check | Scope |
| --- | --- |
| Crossing geometry | All failed-pixel masks on the seven grids in Table 1. The program compares signed unions with Boolean Möbius inversion and checks the span bound, retained pairs and triples, and row identity. |
| Full probability | At $W=3$, $H=6$, $t=2$, the calculation over 5,147 nonempty unions agrees with an independent transfer over corner counts for every $\lambda>0$. |
| Boundary examples | A two-row correction at $t=0$, the width-two exception, a negative $T$ outside the stated regime, and two different weights at $t=1$ for sets covering thirteen corners. |
| Numerical intervals | At $W=3$, $t=2$, $\lambda=16$, the six-row result uses the full polynomial. For $H=2\cdot10^{49}$ the program evaluates $T$ and applies Theorem 1 to enclose the probability in $[0.799250263,0.799258860]$. |

The general proof is analytic. The verifier's “stronger” error budget uses the term $3L^2$ in (4). Its additional comparison uses the looser term $13L^2+9L^3$.

## Check the files and rebuild the paper

Check the distributed files before rebuilding. `SHA256SUMS.txt` covers only `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. It excludes `.zenodo.json` and `SHA256SUMS.txt` itself. The companion archive has its own manifest.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`. To rebuild the paper in a separate directory, run Tectonic from the repository root. The figure and bibliography are in the source.

```sh
mkdir -p build
tectonic --outdir build main.tex
```

The rebuilt paper is `build/main.pdf`. PDF timestamps can change the checksum of a local build.

## Citation

Peiwei Wu and Qian Peng. *Line breaks in a four-corner Poisson model of EUV lithography*. December 28, 2026. Companion v1.0.1, [GitHub repository](https://github.com/zxcipo753/euv-lithography-shot-noise-exact-stochastic-bounds). See [CITATION.cff](CITATION.cff) for the author identifiers and preferred citation.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
