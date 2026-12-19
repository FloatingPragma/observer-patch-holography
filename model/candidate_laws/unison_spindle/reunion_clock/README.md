# Which part of the return can a clock read?

[Plan](PLAN.md) · [Sign reader](compare.py) · [Recorded comparisons](results.json) · [Independent tests](test_compare.py)

## 1 · How to select a return

Use the unchanged unpulsed Spindle law on all 176 L2 and four L3
[complete settlements](../reunion_stock/REPLAY.md). Homes 0 and
319 or 0 and 1279 unpack and compare the same active reports after
delivery. The active labels are those of the originating homes.
The reference calibration is $\pi/(6\log 3)$ modular units per
active write. The receiver's final seal is separate.

Use the [same matched pairs](../reunion_stock/MOTION.md) at
labels 2, 4, …, 22, requiring all four intervening holds. Retain
those in which the vacancy or double changes sides on both
meetings. At the first closing both hands give signs and reset.
Neither can exchange again until the next central meeting. Each
starts the next write fresh, takes one free turn, crosses the
central link and can continue through later appointments.
Trace both hands to their **final** detectors in that write.
Keep each sign once. This procedure uses the transaction words,
trigger masks and first and second visits. The sign values remain
hidden until scoring. Selecting returns says nothing about an
unconditional preference to move or stay.

Let $X=1$ if the discrepancy is at the lower address between
meetings. If $g$ is the difference in like-partner counts, then
$J=2+(2X-1)g$ of the four intervening comparisons leave a free sign.
The conditional entropy comparison uses this number. The two
meetings always have the same label separation. Also, a trigger
can reveal a transfer just by its presence. These facts motivate
using the *answers* of both clocks as the separate measurement.

## 2a · Distinguishing propagation from a change of clock rate

Let $d=\pm1$ be the lower home's first gain. The link used by
the returning hands is the previous link multiplied by

$$
 \exp[(E-\nabla V/3+dY)/3],\qquad
 Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2).
$$

This follows from [the link step](../../unison_loom/connection.py).
$Y$ commutes with the two blocks throughout the transported path.
For the lower-to-upper hand put $\sigma=1$ and for the other put
$\sigma=-1$. The relative phase from the first gain is
$5\sigma d/18$. The two hands have opposite responses to this
gain. A common clock change acts on both in the same direction.

For a hand with the native kick, use the
[clock polynomial](../clock.py) to compute the axial, transverse
and doublet coefficients $a,b,c$ from measured settings and
transfers. The elapsed turn $u$ here is in units of active writes.
For gain factor $f$ the probability of the plus sign is

$$
 \left|(a+b e^{-i\theta u})e^{i(f-1)\sigma d/9}
       +c e^{-i\rho\theta u} e^{-i(f-1)\sigma d/6}\right|^2,
 \qquad \theta=\pi/6,\quad \rho=(3+\sqrt 5)/2.
$$

The native choice is $u=f=1$. The comparison changes one term at
a time. Set $f=0,-1$ to omit or reverse the selected kick while
keeping all transactions and other settings fixed. Set $u=0$ to
stop the free turn. Finally use $u=1+\lambda(J-2)$ on both hands.
This last comparison tests a particular linear response of both
clock rates to the count. There is no independently determined
physical value of $\lambda$ here. Rival probabilities are
calculations, never measured signs of a second run.

## Comparing the signs

Let $p$ and $q$ be the reference and rival plus probabilities.
For the observed answer $b$, score
$\log[p(b)/\min(1,q(b)+10^{-7})]$. Clip the two probabilities
to $[10^{-12},1-10^{-12}]$ before scoring. The denominator
includes an empirical numerical allowance. At any rival within
that allowance the conditional expected likelihood ratio is
at most one. The product test assumes independent signs given the
settings. The active changes, appointments, resets and stop are
independent of the values of the hand signs in this law. The
[plan](PLAN.md) uses an exploratory cutoff of $\log(600000)$
or 13.305 over at most 200 histories or pools, three panels
and ten alternatives. The archive has been studied before.
Each pool checks one common prediction across preparations.
No observer sees that pool.

The saved scores give the sum of observed log ratios, the
conditional mean and the conditional variance at the reference.
For individual plus and minus log scores $a_+,a_-$, these last
two are the sums of $p a_++(1-p)a_-$ and
$p(1-p)(a_+-a_-)^2$. They show the sensitivity of the actual
settings. Only the $J\ne 2$ panel contributes information
about the common clock change. The all-sign panel also contains
the negligible numerical penalty for every insensitive sign.

## Results on the archived signs

| Panel | Signs | Plus | Predicted plus | Log gain over fair | Over stopped | Over omitted kick | Over reversed kick |
|---|---:|---:|---:|---:|---:|---:|---:|
| L2 all | 4,578 | 1,237 | 1,211.52 | 1,120.27 | 502.18 | 41.03 | 179.61 |
| L2 both hands cross once | 1,522 | 418 | 413.58 | 375.64 | 186.31 | 8.38 | 52.46 |
| L2 count differs from two | 968 | 267 | 258.19 | 229.08 | 102.76 | 2.27 | 23.11 |
| L3 all | 390 | 115 | 107.30 | 78.43 | 62.46 | 3.39 | 16.15 |
| L3 both hands cross once | 100 | 35 | 29.91 | 21.53 | 19.86 | 3.29 | 9.60 |
| L3 count differs from two | 72 | 20 | 19.17 | 14.94 | 22.92 | −0.95 | −0.01 |

The L2 pool resolves the predicted effect of the first crossing
on the transported signs. Restricting to one crossing each or
to changes of count retains the challenge to reversal, while
omission becomes inconclusive. L3 collectively challenges reversal
on the full panel. No history on its own clears the cutoff against
either change of kick.

## 2b · Does the count predict a common extra turn?

Keep the kick and use the sensitive signs alone. Each prediction
column gives the reference mean log gain and one standard deviation.

| Change per excess sign, in turns | L2 observed | L2 prediction | L3 observed | L3 prediction |
|---|---:|---:|---:|---:|
| −1/2 | 30.50 | 39.63 ± 9.26 | 9.74 | 3.96 ± 2.90 |
| −1/4 | 4.85 | 10.59 ± 4.72 | 3.62 | 1.05 ± 1.52 |
| −1/8 | −0.25 | 2.73 ± 2.37 | 1.53 | 0.28 ± 0.78 |
| +1/8 | 4.89 | 2.80 ± 2.39 | −1.00 | 0.26 ± 0.72 |
| +1/4 | 14.26 | 11.31 ± 4.89 | −1.52 | 1.05 ± 1.46 |
| +1/2 | 47.65 | 45.13 ± 10.32 | −1.24 | 4.24 ± 3.15 |

The L2 pool challenges the two half-turn changes and positive
quarter turn. The negative quarter turn and both eighth turns
are inconclusive. The restricted L2 panel with exactly one
crossing per hand challenges only the positive half turn.
No L3 shift or individual history clears the cutoff. This
comparison does not determine a confidence interval for a
continuous coupling.

**Can the detector separate the two responses in principle?**
At L2-826093, edge 140, the two returning hands reach homes
270 and 258 at label 21 after both reset at label 20. Each
crosses once and $J=3$. The calculated Jacobian of their plus
probabilities with respect to $(f,\lambda)$ at $(1,0)$ is about

$$
 \begin{pmatrix}
 -0.07992 & -0.24710 \\
  0.05722 & -0.28348
 \end{pmatrix}.
$$

The numerical determinant is 0.03679. This example checks local
sensitivity of the conditional instrument. Two actual signs
alone cannot measure two probabilities. A separate
[interval calculation](../outside_survey/CLOCK.md) verifies
the sign of this determinant on the same matched encounter.

**Interpretation.** The opposite phases arise from the supplied
link coupling of the unchanged law. This test gives no independent
measurement of area, fixed volume, elapsed time within a contact
or curvature. A different detector reference or a different
mapping of entropy to proper time requires another test. A
physical interpretation must predict a separately calibrated
response to the same count.

## Reproduction

Use the [pinned paths and hashes](../outside_survey/REPLAY.md) and the
repository model environment. The archive command overwrites
the derived results. The tests need only the checkout.

~~~sh
python -m model.candidate_laws.unison_spindle.reunion_clock.compare "$DATA" "$RUN" "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/reunion_clock
~~~

The [independent check](test_compare.py) opens the supplied
L2-826093 deliveries and uses earliest service, the native link
exponential and direct propagation of the reset hands. It
recomputes the reference and all changed turn and gain forecasts.
The polynomial uses latest service and an independent series
expansion. The two implementations agree within $10^{-8}$ on
this history. This numerical comparison is separate from the
probability allowance used across the archive.
