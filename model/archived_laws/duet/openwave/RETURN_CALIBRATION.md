# Separating the clock advance from the effect of a crossing

**A blank contact and a refund at 1 predict five other refund
comparisons.** Four signed detector means on each preparation suffice
to infer a clock step of .163627 radians, an inverse price of .062500
per work unit and a relative link angle of .277778 radians. The
inference uses the phase answers, the local offer weights and the
price difference. It needs no value for the port turn or the detector's
fixed phase. Each new setting has its own blank.

[Native calculation](return_calibration.py) · [Receipt](return_calibration.json) ·
[Repeated departures](RETURN_LINK.md). Run from the repository root

~~~sh
python -m model.candidate_laws.duet.openwave.return_calibration
~~~

## 1 · Two preparations of the single at 0

Use a sign $s$ at $j=1,4,6$ opposite $-s$ at 13. Compare the
following records under the full lottery.

* **Refund.** Start at a marked departure from 0 in the
  [recurring pair](RETURN_LINK.md). The traveller is now at $j$.
  All reserves are 3. The new single at 0 has tag 0 or 3.
  Observe every question touching 0. While it waits for that
  contact, the visitor at $j$ stays in its doublet at fixed price.
* **Blank.** Start the sign at $j$ in the upper doublet, the opposite
  at 13 and the other loads single. Open the edges blank. Give 0
  and $j$ reserve 3.5 and the others 3. Supply the same tag ray at 0.
  Other hands have the standard opening. Watch every question touching
  **either** 0 or $j$. This prevents an earlier turn or payment at
  either end from entering the blank. Elsewhere both spare halves
  are inaccessible and no move is funded.

For each $k=0,1,2,3,4$, require the first $k$ watched questions
to be faces touching 0 with 0 ready. Sum every other answer. All
faces are stable. Each adds one tick at 0. Next require a move
$j\to0$. The combined price debit is +1 on the blank and −1 on
the refund. Read the phase of the single arriving at $j$.
Score +1 for the same tag, −1 for the other of 0 and 3, zero for
everything else **including every failed prefix**. Call the mean
$X_k$ and the probability of the entire match through the move $H_k$.
All terminal work labels enter. Previously recorded questions
determine the matches without using proposal order as time.

## 2a · Extract two angles from counts

On a watched question let $f$ be the proposal weight of a face
touching 0 and $w$ that of the required load setting. They are
$(.3,.052)$ on the blank and $(5/11,13/165)$ on the refund.
Write $p,d$ for ground and upper readiness at that price. Each
additional face multiplies the interference term by
$r e^{-i\delta}$, with $r=f\sqrt{pd}$. This uses only the two
components of the tag and the [diagonal filters](../SPEC.md).
The mean and total match probability have different forms,

$$
 X_k=\Re[Z(r e^{-i\delta})^k],\qquad
 H_k=wf^k d(p^{k+1}+d^{k+1})/2.
$$

The program computes these records from the executable. Recover
$r,\delta,Z$ from $X_0$ through $X_3$ by solving

$$
 X_{k+2}=A X_{k+1}-B X_k,\quad
 r=\sqrt{B},\quad \delta=\arccos(A/(2r)),\quad
 Z=X_0+i\frac{X_1/r-X_0\cos\delta}{\sin\delta}.
$$

This chooses the principal positive frequency. Reversing the
quadrature convention conjugates the inferred phases. The
four-contrast solve is sensitive to sampling error. The condition
numbers here range from about 5.6 to 613. The comparisons use
computed branch probabilities, with no claim of sample precision.

## 2b · Predict what other observers can check

Use the positive sign at 1. Put $a=r/f$. On lowering both prices by
one half, the ratio $L=a_{\rm refund}/a_{\rm blank}$ is 1.0317434.
Thus the exponential calibration gives $\beta=2\log L$. The
phase step inferred from the blank is $\delta=.1636271243$.
Duet identifies it with $\log(d/p)$, predicting
$p=a e^{-\delta/2},d=a e^{\delta/2}$. This identification is tested
by all the $H_k$, which were left out of the fit.

The common turn, work attenuation and final analyser cancel from
the ratio of complex amplitudes. Read $\theta=\arg(Z_{\rm refund}/
Z_{\rm blank})$ at positive sign and receiver 1. For each of the
other five sign and receiver choices, use only its blank to predict

$$
 Z_{\rm refund}=
 \frac{w_{\rm refund}}{w_{\rm blank}} L^2 Z_{\rm blank} e^{is\theta},
 \qquad
 r_{\rm refund}=f_{\rm refund} L a_{\rm blank}.
$$

One factor $L$ comes from the visitor's readiness, one from the
interference term on the single. Hold the clock step fixed. All 25
held refund means agree within $10^{-11}$. The fifth mean also
checks the four-point recurrence at the calibration setting.

| Sign | Receiver | Refund mean without extra ticks | After four extra ticks |
|---|---:|---:|---:|
| + | 1 | −.007462 | −.001020 |
| + | 4 | .042095 | .000464 |
| + | 6 | .048400 | .000893 |
| − | 1 | −.009062 | −.001051 |
| − | 4 | .048726 | .001296 |
| − | 6 | .049244 | .000999 |

For comparison $H_4$ is .00021805 on the blank and .00210025
on the refund. With the phase deleted, the ratio of amplitudes is
positive real. The [fixed-offset test](RETURN_LINK.md) also uses
both signs at a single price. A reference that itself changes with
the signed passage could mimic this result. Matching a retraced
contact alone cannot locate the phase along a path.

This measures a transition on the single. The [first-return test](FIRST_RETURN.md)
follows the sign itself with a different clock. Neither angle supplies
a rest energy, an absolute electric charge or a physical range law.
