# Sharp last-iterate and time-average rates for noisy SignSGD

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 28, 2026 · v1.1.1

[Paper](main.pdf) · [Source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

[All versions on Zenodo](https://doi.org/10.5281/zenodo.25747861) · [Source repository](https://github.com/zxcipo753/noisy-signsgd-exact-last-iterate-convergence-rates)

The paper gives matching bounds jointly in dimension, horizon and step size for a fixed uniform noise law. The accompanying Lean 4 archive proves all five numbered results. The formal and analytic proofs use different constructions in several places.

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

## Formalization

The Lean 4 proofs cover the joint rates and both witnesses in Theorem 1, the two interval comparisons in Lemma 2, the crossing laws in Lemma 3, the critical expansions and limit in Proposition 4, and the predictable-policy bounds in Theorem 5. The lower witness in Theorem 5 works for every feasible policy. A randomized choice of active prefix realizes the upper bound in the same policy space.

The sharper fixed-dimension coefficient $6\cdot2^d d$, the mistiming argument in Section 7, the unnumbered projected-gap and dimension bounds in Section 8.1 and the general initial-gap bounds in Section 8.2 have analytic proofs. The numerical examples in Section 9 are checked separately by Python.

To check the formal archive offline, place `NoisySignSGD-lean4-e2e-v111.tar.gz` beside `main.tex` and `verify.py`. Use Python 3.12 or later with `lzma` for the extraction command, starting with an unused `bundle` directory name.

```sh
python3 -m tarfile --filter data -e NoisySignSGD-lean4-e2e-v111.tar.gz bundle
python3 -I -B bundle/check.py .
python3 -I -B bundle/check.py --audit .
```

The archive SHA-256 is `862d22f2365b7ad17a05c28c973361b47dceef0331978b789ec1f69a4568e604`. Files sit at the archive root. The checker verifies the bundle manifest, export, both recorded runs and the supplied manuscript and companion. The optional `--audit` step runs `audit.py` against both sets of logs, using about 300 MB of temporary disk space. These are integrity and export checks. See `bundle/SCOPE.md` for the statement map and `bundle/README.md` for independent kernel replay.

## Reproduction

From the directory containing these files, run Python 3.8 or later with assertions enabled. The checks use only the standard library, exact rational arithmetic and outward-rounded intervals. They require no network access or random samples.

```sh
python3 -I -B verify.py
```

The script exits with status zero and prints `PASS: all finite checks for noisy SignSGD` on success.

| Calculation | Scope |
| --- | --- |
| `check_edges` | Both conditional variance identities, both orientations including reverse-only edges, the two-sided estimate on every suffix, the one-sided estimate on the full interval and an enclosure check of the entropy expansion. |
| `tilted_path_check` | An interval check of entropy balance by enumerating all six-step planar paths and conditioning on an endpoint event. |
| `passage_check`, `check_embedding` | One-dimensional first-hit moments with a geometric tail bound and exact agreement of first-coordinate marginals in a three-dimensional example. |
| `constant_checks`, `flat_examples`, `placements`, `timing_control` | Scalar inequalities, both slope regimes, rounded placements, integral estimates and an analytic example of mistiming. |
| `block_check` | Sufficient timing and area inequalities in the two regimes of the coupled block. No high-dimensional paths are simulated. |
| `schedule_check` | Travel-time inequalities, comparison paths and projected noise variance on an eight-step adaptive walk, and the two placement regimes at unit gap. |
| `terminal_dp` | The three rows of the numerical table at $T=4096$, including the final observation in the average. |

For the logarithmic identities the script checks overlap of rational enclosures. It bounds the width of the directed-divergence and conditioned-balance calculations by $2^{-70}$. The table calculation discards paths outside a finite interval, rounds masses down in multiples of $2^{-112}$ and charges the missing mass at the maximum squared slope. Output fields ending in `_ppm` use units of $10^{-6}$ and `ratio_centi` uses units of $10^{-2}$. These finite calculations illustrate the proofs. The all-parameter inequalities and asymptotics do not depend on the checks.

## File integrity and typesetting

The five entries of `SHA256SUMS.txt` cover `main.tex`, `main.pdf`, `verify.py`, `README.md` and `CITATION.cff`. Deposit metadata in `.zenodo.json` is excluded. Check these files before rebuilding.

```sh
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1798416000 tectonic -X compile main.tex
```

The figure and bibliography are included in the source. The release PDF was built with Tectonic 0.17.0. The epoch fixes the PDF date at midnight UTC on December 28, 2026. Byte reproducibility assumes the same engine and TeX bundle.
