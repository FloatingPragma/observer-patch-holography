# Which later field readings can one observer predict?

**A forecast using the measured history of turns and transfers
works on a fresh settlement.** On [L3-919006](LOCAL.md) the
observer can predict part of the next magnetic impulse. Two
different instruments resolve the gain even when the target is
restricted to the first 63 angular components. The simplest
equation for propagation in the smooth modes fails. The tested
[three-dimensional ball](RADIAL.md) loses to a surface model
on the longer of two earlier histories.

A [separate four-write test](HOME.md) uses only home 0's own
three contacts before any survey arrives. On a fourth complete
settlement it resolves a forecast on two instruments. A
[directional test](AXES.md) asks what those local readings
can distinguish.

## 1 · Which records enter

Each survey is an ordinary neutral Shuttle settlement on 1,280
homes. Each origin counts $\pi/(6\log 3)$ on its reference
clock per active write. Receiver 0 can replay the aligned
reports after its own seal. Receiver 1279 checks the same
reports at a different local seal. Count each history once.
This tests prediction in the order of the origin records.
A receiver during repair may still lack the distant reports.

| Start | Strict repairs | Active writes | Seal at 0 | Seal at 1279 | Use |
|---|---:|---:|---:|---:|---|
| [717002](../circulation/L3.md) | 191 | 4,388 | 4,436 | 4,432 | Earlier survey |
| [818010](../circulation/level3_repeat/receipts.json) | 166 | 514 | 562 | 558 | Earlier survey |
| [919006](held_l3/receipts.json) | 187 | 1,717 | 1,765 | 1,761 | Reserved for [the local rule](HELD_PLAN.md) |

The angular tests below use the first two surveys. The last
survey tests the local predictor fixed after those comparisons.
[The optical implication](FOCUS.md) uses all three retrospectively.
Each test family states its own error allowance. No joint
allowance across the entire research programme is implied.

## 2a · Can the electric and magnetic readings predict each other?

[Plan](PLAN.md) · [Reader](read.py) · [All measurements and controls](result.json)
· [Independent verification](audit.py) · [Algebraic checks](test_read.py)

Use the incidence $C$ of edges and consistently oriented rings.
For the first $r$ nonconstant orthonormal eigenvectors $U$ of
$C^\top C$ let $D$ contain the square roots of their eigenvalues.
The columns of $P=CU D^{-1}$ are orthonormal. Write
$B=2C\operatorname{diag}(s/m)$ with $s$ the recorded ring
orientation relative to $C$ and $m$ the ring length.
Use the signed transfer $f_t$ from both parties' words.
The ideal readings in these coordinates are electric flux
$X_t=P^\top E_t$ after write $t$, transfer $J_t=P^\top f_t$
and magnetic impulse $H_t=-P^\top Bz_t$ from the imaginary
trace combination $z_t$. Test

$$
X_t=X_{t-1}+J_t+H_t,\qquad H_{t+1}=H_t-KX_t .
$$

The first equality tests the [field balance](../circulation/L3.md).
The second uses the [measured central response](../circulation/SMOOTH.md).
Set $K=2D Q_t D/3$ from the 32 most recent real trace labels
ending at $t$. Keep this matrix fixed over the prediction.
The second equality would require this response to account for
the whole change, including any effect of other modes, large
rotations and changes outside the central phase.

Use opening means $Y_t$ to read $X_{t-1}$. Condition on the
route, the opening differences, nonterminal closing errors,
underlying signals and real trace channels. Under the
[instrument calibration](../cycles/METHOD.md) the opening
mean error has covariance $3I$. The independent impulse error
has covariance $R=(39/25)P^\top B B^\top P$. At horizon $h$
the initial pair and the final pair have independent errors.
The current sequence is an input. At 16 steps this is a
prediction conditional on the intervening transfers. No
later field measurement enters the prediction.

With $V=\operatorname{diag}(3I,R)$ the forecast residual has
covariance $S=V+A^h V(A^h)^\top$ under the rule, where

$$
A=\begin{pmatrix} I&I\\-K&I-K\end{pmatrix}.
$$

For disjoint blocks use the sum of $r_b^\top S_b^{-1}r_b$
for residuals $r_b$. Also project onto the preselected
[direction](PLAN.md) using the closing selector and normalize
by its error. The balance check uses the measured intervening
impulses and has covariance $6I+hR$. It never stands in for
the forecast. Start at 32, advance by $h+1$. Use the allocated
upper tail $0.01/138$ for power and absolute score 3.96805
for direction.

| Survey | Horizon | Balance, all ranks | Full rule rejected at ranks | Direction alone rejects at ranks |
|---|---:|---|---|---|
| 717002 | 1 | Retained | 8, 15 | None |
| 717002 | 16 | Retained | 3, 8, 15 | 8, 15 |
| 818010 | 1 | Retained | None | None |
| 818010 | 16 | Retained | 15 | None |

All twelve balance tails lie between 0.099 and 0.883. Where
the full forecast survives, at least one alternative also
survives. For example, the three-mode one-step power tail
on 717002 is 0.00121 for the full rule and 0.00130 without
restoration. A single weighted contrast over all writes
allows a restoring multiplier from 0.0373 to 2.0367 on the
first 15 modes of 717002. All five other intervals include
zero. This single contrast misses discrepancies resolved
at other durations.

## 2b · What would establish a third spatial direction?

* [Time dependence](TUNE.md) lets the measured matrix update
  each write. Across four durations no constant real multiplier
  fits any tested rank on either settlement.
* [Directional response](PROFILE.md) changes in more than one
  pattern on both surveys. A single scale factor multiplying
  one fixed directional pattern fails even with isotropic shifts.
* [Memory](ORDER.md) has a lower bound under constant affine
  dynamics driven only by the retained currents. On 717002 the
  first three modes together need at least eight coordinates.
  Additional coordinates can describe memory at the surface.
* [Radial test](RADIAL.md) withholds another angular band.
  The tested reflecting ball fails to earn a preference.
  [Local history](LOCAL.md) does improve predictions. It uses
  the measured local traces and closing meters across the network.

The [OPH observer-ball proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1444)
reconstructs a smooth massless solution from outgoing light-front
data under its specified diamond and wave hypotheses. The
[AdS boundary reconstruction of Hamilton and collaborators](https://arxiv.org/abs/hep-th/0606141)
also uses a specified geometry. Here the missing comparison is
a calibrated radial prediction, for example an independently
timed return at a second distance from the same source.
The recorded reference labels and a successful angular forecast
alone leave the depth assignment open.

[Replay every comparison](../REPLAY.md#replay-the-field-predictions)
