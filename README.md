# Sharp last-iterate and time-average rates for noisy SignSGD

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 28, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation metadata](CITATION.cff)

## Result

Start at zero and take $T$ steps of SignSGD with a constant step $T^{-1}\leq\eta\leq T^{-1/2}$. Each coordinate receives independent uniform noise on $[-1,1]$ before the sign is taken. The loss has a Euclidean 1-Lipschitz gradient, each partial derivative has magnitude at most $1/2$, and the initial gap is at most one.

Write $G_t=\mathbb E\|\nabla f(X_t)\|_2^2$. Theorem 1 gives matching bounds for every integer $T\geq1$ in fixed dimension $d$.

| Output | Statistic | Worst-case order |
| --- | --- | --- |
| Deterministic final iterate | $G_T$ | $\min\{1,1/(T\eta^{3/2})\}$ |
| Independently and uniformly sampled iterate | $\overline G_T=T^{-1}\sum_{t=1}^T G_t$ | $1/(T\eta)$ |

The second row averages the squared gradient norms along the trajectory. Evaluating the gradient at the arithmetic mean of the iterates is a different problem. At $\eta=T^{-2/3}$ the worst final value has constant order while the worst time average decays as $T^{-1/3}$. For each pair $(T,\eta)$ a single one-dimensional loss gives both lower bounds. The theorem makes no claim of optimal dimension dependence or persistent failure on one fixed loss.

Sections 2 and 3 compare times two steps apart using relative entropy. Sections 4 and 5 construct the loss and control the probability of reaching and staying in the steeper region. Section 6 explains how a logarithmic delay in the mean passage time changes the placement of that region. Section 7 gives three finite examples.

## Reproduce the arithmetic checks

Run from the directory containing `verify.py` with Python 3.8 or newer. The script uses the standard library, takes no input, and runs offline without sampling.

```sh
python3 -I -B verify.py
```

A successful run exits with status 0 and ends with `PASS: all finite checks for noisy SignSGD`. Keep assertions enabled.

| Checks | Scope |
| --- | --- |
| `constant_checks` and `flat_examples` | Rational inequalities in the proof and four constant-slope cases, including $T=1$ and both step-size endpoints. |
| `check_edges` | The two-step comparison on a planar Huber loss at $T=12$. The 4,056 ordered pairs include 780 with zero forward mass. Two test functions exercise the variance identity. The directed entropy sum is enclosed to width below $2^{-70}$. |
| `passage_check` | First-hit moments from 1,024 exact survival probabilities and a geometric tail bound, compared with (8). Treating each crossing as a homogeneous walk fails this test. |
| `check_embedding` | The first-coordinate law of a three-dimensional example agrees exactly with its one-dimensional counterpart at each of 12 steps. |
| `placements` | Six choices of $(T,\eta)$ spanning both sides of the transition, including two critical cases. The script checks (11)–(16) and (19) at the ramp end and midpoint. |
| `timing_control` | At $T=2^{1536}$, evaluates analytical bounds on the variance and the probability of reaching a mistimed plateau. It uses the inequalities directly. |
| `terminal_dp` | The three examples at $T=4096$ in Section 7, with total lost probability below $2^{-40}$ in each run. |

The calculations use exact integers and fractions or outward-rounded intervals. For the six placements, the program visits every ramp cell. On the plateau it computes a prefix, then bounds the remaining moments between their homogeneous limits and the last upper bounds by monotonicity of (8). Fields ending in `_ppm` use units of $10^{-6}$, and `ratio_centi` uses units of $10^{-2}$. The proof establishes the all-horizon claims and asymptotic limits.

## Check the files and build the paper

The manifest covers all six other files, including `.zenodo.json`. To verify the distributed bytes on macOS, run

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`. To rebuild in a separate directory, use a TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages, geometry, booktabs, microtype, TikZ and hyperref.

```sh
mkdir -p build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
```

The bibliography and diagram are embedded in the source. The rebuilt paper is `build/main.pdf`. PDF metadata and TeX distributions can affect the file hash.
