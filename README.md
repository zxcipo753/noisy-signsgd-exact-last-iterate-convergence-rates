# Sharp last-iterate and time-average rates for noisy SignSGD

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 28, 2026

[Paper](main.pdf) · [Source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

[First public deposit](https://doi.org/10.5281/zenodo.25747862) · [All deposits](https://doi.org/10.5281/zenodo.25747861)

The first deposit establishes the fixed-dimensional rates. The manuscript here gives matching bounds jointly in dimension, horizon and step size, including the cost of starting at a global minimum. The separate formal development described in Section 9 covers the original bounds. The dimension, schedule and initial-gap refinements have analytic proofs.

## Results

Starting at zero, take $T$ sign steps of constant length $\eta$ in each coordinate, with $T^{-1}\le\eta\le T^{-1/2}$. Before each sign operation add a fresh independent uniform vector on $[-1,1]^d$ to the gradient. The loss has Euclidean 1-Lipschitz gradient, partial derivatives bounded in magnitude by $1/2$ and initial gap at most one.

Write $G_t=\mathbb E\|\nabla f(X_t)\|_2^2$, $n=T\eta$ and $B=1+d\eta\log(1+n)$. Theorem 1 gives the following worst-case orders with universal constants.

| Output | Statistic | Order |
| --- | --- | --- |
| Final iterate | $G_T$ | $d\eta+B\min\{1,\sqrt{B/\eta}/n\}$ |
| Uniform iterate independent of the run | $T^{-1}\sum_{t=1}^T G_t$ | $d\eta+1/n$ |

A single loss for each parameter choice gives both lower bounds. In fixed dimension, at $\eta=T^{-2/3}$ the terminal value can stay bounded away from zero while the average decays as $T^{-1/3}$. Section 8.2 gives the two separate suprema when the gap bound is any $\Delta\ge0$. None of these statements evaluates the gradient at the arithmetic mean of the iterates.

Sections 2 and 3 compare times two steps apart and bound the entropy of the reversed steps. Sections 4 and 5 time a one-dimensional descent. Section 6 uses two coordinate blocks to show why the logarithm is necessary. Section 7 computes the critical passage delay. Section 8 studies predictable step sizes. Section 9 contains three finite examples.

For nonnegative scalar steps chosen before the fresh noise, let the total step size be in $[n-w,n]$ and the sum of squared steps be at most $Q$ almost surely, with $1\le n\le\sqrt T$, $0\le w\le n$ and $n^2/T\le Q\le1$. Zero steps are allowed. Theorem 5 gives the optimal worst-case terminal order $1/(1+w+\sqrt{nQ})$ in fixed dimension. It also gives a sufficient range for matching bounds with universal constants in growing dimension.

## Reproduction

From the directory containing these files, run Python 3.8 or later with assertions enabled. The checks use only the standard library, exact rational arithmetic and outward-rounded intervals. They require no network access or random samples.

```sh
python3 -I -B verify.py
```

The script exits with status zero and prints `PASS: all finite checks for noisy SignSGD` on success.

| Calculation | Scope |
| --- | --- |
| `check_edges` | Both conditional variance identities, both orientations including reverse-only edges, all suffixes of a planar example and the entropy expansion. |
| `tilted_path_check` | The entropy balance for a walk conditioned on an endpoint event, checked by enumerating six-step sign paths. |
| `passage_check`, `check_embedding` | One-dimensional first-hit moments with a geometric tail bound and exact agreement of first-coordinate marginals in a three-dimensional example. |
| `constant_checks`, `flat_examples`, `placements`, `timing_control` | Scalar inequalities, both slope regimes, rounded placements, integral estimates and an analytic example of mistiming. |
| `block_check` | Sufficient timing and area inequalities in the two regimes of the coupled block. No high-dimensional paths are simulated. |
| `schedule_check` | Travel-time inequalities, comparison paths and projected noise variance on an eight-step adaptive walk, and the two placement regimes at unit gap. |
| `terminal_dp` | The three rows of the numerical table at $T=4096$, including the final observation in the average. |

The table calculation rounds masses down in multiples of $2^{-112}$ and charges the missing mass at the maximum squared slope. Output fields ending in `_ppm` use units of $10^{-6}$ and `ratio_centi` uses units of $10^{-2}$. These finite calculations illustrate the proofs. The all-parameter inequalities and asymptotics do not depend on the checks.

## File integrity and typesetting

The manifest covers the six other files, including the deposit metadata. Check it before rebuilding. On systems with GNU coreutils, `sha256sum -c SHA256SUMS.txt` is equivalent to the first command below.

```sh
shasum -a 256 -c SHA256SUMS.txt
mkdir -p build
tectonic --outdir build main.tex
```

The figure and bibliography are included in the source. Tectonic needs its usual TeX bundle on first use. A locally generated PDF may differ in metadata.
