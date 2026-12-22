# Can one constant rescale the angular restoring response?

## 1 · Fixed comparison

Use the same two [sealed histories](../circulation/L3.md) separately.
This follow-up uses earlier results. Receiver 0 uses its final survey
of aligned origin writes. Receiver 1279 checks the same measurements.
One origin reference interval is $\pi/(6\log 3)$ per active label.
Use the [propagation test](PLAN.md) projections for the first 3, 8
and 15 nonconstant graph modes. Allow a different real constant
$a$ for each history and rank. No change to repair or memory.

## 2a · Question and test

Can the ideal measurements obey

$$
H_{t+1}-H_t+aK_t X_t=0
$$

at every active step $t=32,\ldots,T-1$? Fix the measured matrix
$K_t$ from the 32 real quadrature readings through $t$, as in the
[reader](read.py). Use the imaginary quadratures for $\widehat H_t$
and the following opening average $Y_{t+1}$ for $X_t$. This checks
the relation directly. It requires observing that next opening.
It uses neither previous estimates of the scalar nor an assumption
that the electric balance holds.

For $n=1,4,16,64$ take complete blocks of $n$ consecutive increments,
starting at label 32 and advancing $n+1$ labels each time. This
leaves disjoint force readings within each test. Use weights
$w_j\propto\sin(\pi j/(n+1))$ for $1\le j\le n$, zero outside.
Normalize so $\sum_{j=1}^{n+1}(w_j-w_{j-1})^2=1$.
For each block sum the weighted residuals and multiply by $L^{-1}$
where $LL^\top=R$ is the single force reading error covariance.
Condition on the route, true signals and real trace channels.
Opening differences determine transfers and the priority uses
closing meters. Neither the opening means nor the imaginary
meter errors feed back. Under the operational equation each
result is centred Gaussian with covariance

$$
I+a^2 W_b,\qquad W_b=3 L^{-1}
\left(\sum_{j=1}^n w_j^2 K_t K_t^\top\right)L^{-\top},
\qquad t=\mathrm{start}(b)+j-1.
$$

For the block diagonal $W$ let $d$ be its dimension,
$s=\operatorname{tr}W$, $f=\|W\|_F$, $p=\|W\|_{\rm op}$.
The sum $S(a)$ of squared whitened residuals is quadratic in $a$.
For $x=\log(24/0.01)$ require

$$
 S(a)\le d+a^2s+2\sqrt{x}(\sqrt{d}+a^2 f)+2x(1+a^2p).
$$

This follows from the [weighted Gaussian square bound](../circulation/SMOOTH.md)
using the eigenvalues of $I+a^2 W$ and the triangle inequality
for its Frobenius norm. Specifically the centred log moment
generating function is bounded by
$z^2\|I+a^2 W\|_F^2/(1-2z\|I+a^2W\|_{\rm op})$
for positive $z$ with positive denominator. The stated threshold
has upper tail at most $e^{-x}$ at the true constant. Intersect
the four quadratic inequalities on the whole real line. Only
tests at the true value require coverage, with 0.01 across the
24 tests. Overlap between tests is allowed. Report all limits,
including disconnected sets and unresolved cases.

## 2b · Scope

An empty intersection excludes this constant rescaling of the
specified angular response under the meter calibration. A
surviving value need not predict propagation. Time dependence,
memory, unresolved modes, the radial interpretation and a
response to gravity remain separate questions.

<!-- End of fixed comparison -->

## Results on the two sealed surveys

**No fixed multiplier survived all four block lengths** for any of
the three ranks on either history. On the shorter survey the first
three modes show why a test at one resolution can mislead. The
16-step averages allow the calibrated value 1. The 64-step averages
allow zero. Their intervals have no point in common. The blocks
sample different labels as well as different frequencies, so this
does not identify which effect caused the disagreement.

[Receiver 0 calculation](tune.py) · [Coefficients and limits](tune.json)
· [Receiver 1279 verification](test_tune.py) · [Preparation and receipts](../circulation/L3.md)

Each cell shows the allowed real constants for that comparison,
rounded outwards. An empty set means that even the best constant
fails the simultaneous upper bound on residual power.

| L3 start | Modes | 1 step | 4 steps | 16 steps | 64 steps |
|---|---:|---:|---:|---:|---:|
| 717002 | 3 | ∅ | ∅ | ∅ | [−0.120, 0.197] |
| 717002 | 8 | ∅ | ∅ | ∅ | ∅ |
| 717002 | 15 | ∅ | ∅ | ∅ | ∅ |
| 818010 | 3 | [−28.976, 29.605] | [−4.965, 5.405] | [0.768, 1.075] | [−0.106, 0.319] |
| 818010 | 8 | [−11.639, 10.742] | [−1.750, 2.011] | ∅ | [0.011, 0.162] |
| 818010 | 15 | [−8.802, 9.517] | ∅ | ∅ | ∅ |

The first survey has 4,388 writes and gives 2,178, 871, 256 and
67 complete blocks. The second has 514 writes and gives 241, 96,
28 and 7. Fifteen of the 24 comparisons exclude the whole line
individually. The test conditions on $K_t$ as an operational input.
An equation for a latent noiseless derivative would require its
own error model. Allowing stochastic forcing or additional modes
also changes the test. The surviving [static angular response](../circulation/SMOOTH.md)
alone gives no propagation equation.

Receiver 1279 independently reconstructs the basis and meters,
weights each force reading by its net contribution, scores at
three gains and uses symmetric covariance square roots. All 24
comparisons agree. In a separate algebraic control a known
constant of 2 survives at all four lengths. Reversing its sign
halfway through makes all four sets empty. These controls test
the calculation only.

Run from the repository root with the two original archives.
The plan digest covers the text before the end marker above.

```sh
python -m model.candidate_laws.unison_shuttle.propagation.tune ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -m model.candidate_laws.unison_shuttle.propagation.test_tune ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -m pytest -q model/candidate_laws/unison_shuttle/propagation/test_tune.py
```
