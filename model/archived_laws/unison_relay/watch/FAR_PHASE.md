# A cut crossing leaves a phase signature at home 5

Home 5 distinguishes a round trip through 8 from a wait at 11.
The trip reduces the exposure to the stored gradient by one unit.
The inferred change in the gradient contribution is $5/18$ radians
for positive polarity. This leaves the clock duration open.
The [duration comparison](travel.py) uses sums of the same
probabilities. This retrospective test uses differences.

[Preparation](FAR_PLAN.md) · [Settlements](far_runs.py) ·
[Receipts](far_receipts.json) · [Reader](far_phase.py) ·
[Intervals](far_phase.json) · [Controls](test_far_phase.py)

## 1 · Two routes at the same meeting write

All 288 complete L0 Relay histories end in the 5–15 exchange on
write 10 or 12. Home 5 reads the hand from 11. Track this hand by
the [signed contact words](PHASE.md), including its last crossing.
Both routes give a single uninterrupted hand, with one free rotation
per active write at reference interval $\pi/(6\ln3)$.

The excursion follows 11, 12, 17, 8, 17, 12, 11. Only home 8 is
outside the cut during that excursion. The outward crossing on
write 4 contributes 3 and the inward crossing on write 5 contributes
$-4$ to the phase weight $M$. At the final exchange both routes add
$T-1$. The predicted weights are $T-1$ for the stay and $T-2$
for the return. A detector pinned only to the endpoints and meeting
write would give equal weights.

## 2a · What the half-turn scans determine

For each route and polarity $q=-1,0,1$ let $x_q=P_q(0)-P_q(\pi)$
at detector 5. The two arguments refer to the initial doublet phase
at 11. In each case the signs in 12 complete settlements bracket
the threshold of the controlled detector. Under common visibility
and a phase linear in $q$, write

$$
 x_q=\operatorname{Re}(Z e^{iq\delta}),\qquad
 \cos\delta=\frac{x_++x_-}{2x_0}.
$$

This cancels the unknown neutral response $Z$ without a frequency
or rate assumption. The neutral contrast must exclude zero. The
intervals below use only the six detector brackets per row. Only
after computing them, compare with $\delta=-5M/18$ for all
$|M|\le T-1$. In this range the magnitudes lie below $\pi$.

| Meeting | Route | Measured $\cos\delta$ | Magnitude in radians | Only compatible $\lvert M\rvert$ |
|---|---|---|---|---:|
| 10 | Stay | [−0.80168, −0.80061] | [2.49912, 2.50090] | 9 |
| 10 | Via 8 | [−0.60693, −0.60582] | [2.22159, 2.22298] | 8 |
| 12 | Stay | [−0.99688, −0.99548] | [3.04649, 3.06247] | 11 |
| 12 | Via 8 | [−0.93540, −0.93430] | [2.77710, 2.78017] | 10 |

The detector-only ratio leaves the sign open. Reversing the
polarity labels reproduces all four cosines. For either sign take
$\operatorname{Re}Z=x_0$ and
$\operatorname{Im}Z=(x_--x_+)/(2\sin\delta)$.
The small sine on the write-12 stay amplifies the threshold error.

## 2b · Electric readings discriminate the two signs

Use the neutral stay as reference. For each target preparation
subtract the reference closes $p$ and, separately, the reference
opening averages $m$. The apparatus supplies matched additive
errors across histories. The [drift calibration](PAIRED.md) gives
the phase change of the hand from the two measurements,

$$
 \Gamma=-\frac5{18}\sum_{k,e} d_{k,e}\sum_{r<k}\Delta p_{r,e}
       =-\frac5{18}\sum_{k,e} d_{k,e}\sum_{r=2}^k\Delta m_{r,e}.
$$

Here $d_{k,e}$ counts signed crossings on the target path. The
neutral stay has zero link angle on all extra crossings through
write 7. All port turns are full, the same free rotation count
applies and the detector is unchanged. These assumptions make it
possible to compare the change of neutral response
$Z_{\rm trip}/Z_{\rm stay}$ with $\exp(i\Gamma)$ at $q=0$.

| Meeting | Paired electric prediction | Compatible neutral phase interval |
|---|---:|---:|
| 10 | −0.26497561 | [−0.26742, −0.26261] |
| 12 | −0.27576571 | [−0.37907, −0.18103] |

Only the negative sign for both polarity phases agrees at either
meeting. This sign determination uses the orientation and weight
of the electric coupling. The near cancellation for positive
polarity is consequential. On write 12 the neutral route shift
of about $-0.27577$ and the cut shift of $+5/18$ together predict
only $+0.00201$ radians between routes.

## A separate prediction on the same records

At each meeting use only the neutral and negative **stay** detector
scans to calibrate the complex response. Let $X=x_0$,
$S=P_0(0)+P_0(\pi)$ and $\alpha$ be the negative stay's electric
shift relative to neutral. Then $Y=(X\cos\alpha-x_-)/\sin\alpha$.
Use the paired electric meters on the other histories to predict

$$
 P(0), P(\pi)=\tfrac12\left[S\pm(X\cos\Gamma-Y\sin\Gamma)\right].
$$

All 16 forecast intervals overlap the measured brackets, including
all 12 excursion thresholds. The reader uses 128-bit ball arithmetic
with $10^{-9}$ allowance on each probability and meter phase.
The comparisons share histories and the controlled common errors.
The result tests a calibrated phase response. It leaves open how
to infer a physical duration or a distance from either clock.
