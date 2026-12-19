# Subcritical number variance for activated random walk on a cycle

Does the motion before particles fall asleep leave a detectable trace in the fluctuations of their final positions?

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Computational checks](#computational-checks) · [Zenodo record](https://doi.org/10.5281/zenodo.25402555)

## Abstract

Start symmetric activated random walk at independent uniform sites of a cycle, with a fixed number of particles and a subcritical density. How much does stabilization change the variance of the count in a long interval? We find a bounded correction to the binomial variance. It converges to a constant as both the interval and its complement grow. The constant depends analytically on the density and begins with $-(1+\lambda)\rho^2/\lambda$ at sleep rate $\lambda>0$. For sufficiently large cycles at sufficiently small densities, stabilization strictly decreases the variance of every nonconstant linear statistic when there are at least two particles. The proof gives an exponential bound on the distance to an edge across which no particle jumps. It also gives a finite-size expansion to any fixed order, and a Brownian bridge limit for the final count process.

Section 9 compares the formulas with finite calculations. Section 10 lists five open questions. The last part of the PDF is a table of notation linking each entry to its section and definition. [Credits and sources](CREDITS.md) identify the earlier results used in the paper.

## Computational checks

All inputs are specified in the source. The programs run offline. They require Python 3.10 or later and a C++17 compiler with the standard library. Keep assertions enabled in both languages.

To check the deposited tables quickly, run these commands in this directory.

```sh
python3 grid.py
python3 verify39.py
python3 forms.py > comparison.new.csv
```

- [grid.py](grid.py) checks the parameter lists, seeds, trial counts and internal identities. It also rejects 13 intentionally damaged variants of each simulation table in memory.
- [verify39.py](verify39.py) checks rational identities and independently solves the two-particle kernel on the finite cycle. It compares 270 simulated summaries with their exact values. Of these, 24 have zero estimated standard error. The largest absolute standardized difference among the others is 2.676. These comparisons share observations.
- [forms.py](forms.py) reconstructs the variance deficit on weights modulo constants. All 78 exact pivots across 21 small systems are positive. Its standard output can be compared with [dilute_comparison.csv](dilute_comparison.csv). The finite checks alone give no general sign theorem.

### Regenerating the tables

This block uses a new directory so the original tables remain available for comparison. The simulation is much slower than checking the deposited files.

```sh
mkdir reproduction
cp cycle.cpp exact39.py grid.py verify39.py forms.py reproduction/
cd reproduction
python3 exact39.py > exact39.csv
c++ -O3 -std=c++17 cycle.cpp -o cycle
./cycle > cycle39.csv
./cycle dilute > dilute.csv
python3 grid.py
python3 verify39.py
python3 forms.py > dilute_comparison.csv
```

The exact table should agree as rational numbers. The integer simulation uses a seeded `mt19937_64` engine with rejection sampling. Floating-point summaries can differ in the last digits across compilers and architectures.

| File | Contents |
| --- | --- |
| [exact39.py](exact39.py) and [exact39.csv](exact39.csv) | Two legal orders, 21 parameter choices, 99 interval lengths counted across cases and 2,511 ordered pairs of intervals up to rotation per order. |
| [cycle.cpp](cycle.cpp) and [cycle39.csv](cycle39.csv) | 37 parameter choices, 1,538,048 paths and 177 rows of interval statistics. |
| [dilute.csv](dilute.csv) | The same program at length 256 with 4, 8, 16, 32 or 64 particles and three sleep rates. In all, 15 parameter choices, 6,094,848 paths and 120 rows. |
| [dilute_comparison.csv](dilute_comparison.csv) | The positive variance deficit divided by the pair factor, its standard error, the line prediction and the signed residual. |

### Reading the columns

In the CSV files `L` is the size of the cycle, `N` is the fixed number of particles, and the sleep rate is `p/q`. Here `p` is the numerator of that rate. The paper uses the letter also for an interval fraction. The column `length` specifies the interval length. A group of rows with the same seed uses the same paths. `trials` gives the number of independent paths in that group and `replays` counts further runs of those same paths.

For an initial count X, a final count Y and a change D = Y − X, the columns `initial` and `final` estimate the variances of X and Y. The column `mixed` estimates Cov(X,D), `d2` estimates E[D²], and `gap` estimates Var(Y) − Var(X). Each path gives the identity `gap = 2*mixed + d2` after averaging over translations. The exact table uses `variance_X`, `variance_Y`, `covariance_X_D` and `second_D` for the first four quantities. For the number of jumps out of site i, multiply by the initial count at site zero before taking the expectation. The results for sites zero and `length` modulo L are `h0` and `h_length`. In particular `covariance_X_D = h_length - h0`. The unweighted mean jump count at one site is `mean_jumps_per_site`.

In the dilute comparison `factor = N*(N-1)/L²`, `estimate = -gap/factor`, and `residual = estimate - coefficient`. Here `coefficient` is the two-particle line prediction and `se` is the standard error of `estimate`, so departures can include higher density terms.

The `_se` columns estimate standard errors over independent paths. All overlapping intervals of a given length are first averaged within a path. The first 64 paths in each group are also replayed in reverse queue order with the same instruction stacks. These 3,328 replays do not add independent samples.

- `prefix_max` and `all_max` record mean maximum absolute discrepancies over prefixes and over all intervals. The second is the range of the prefix discrepancies.
- `sup_y` records the mean maximum absolute deviation of a final prefix count from its mean, divided by the square root of N.
- `jumps`, `gross2` and `net2` are spatial means of jumps per site, squared traffic and squared signed current per edge.
- `cos2` and `cosmix` use the first cosine mode. The former averages its squared change and the latter averages the product of its centered initial value and its change.

## Typesetting

The published PDF was built from [main.tex](main.tex) with Tectonic and a local TeX bundle. With the bundle already cached, run

```sh
tectonic --only-cached --untrusted --keep-intermediates --keep-logs --reruns 3 main.tex
```

All figures are drawn in the source. This command does not run the simulation. A new build can change the pagination and file digest. The [notation link record](main.notation.json) describes the PDF included here.

## Further reading

[Math Brain research atlas](https://yspennstate.github.io/math-brain/) · [Personal website](https://yspennstate.github.io/)
