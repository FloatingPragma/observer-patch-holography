# Does the same signal take longer to reach a listener later?

**A delay based on angular separation predicts the rise in
sensitivity at other launches.** The steady fit beats a clock
alone by 3,256 squared meter units with a noise standard
deviation of 216. Small changes in either direction remain
plausible. A second test puts a limit on rapid expansion if
the calibrated response weakens with physical separation.
Neither comparison identifies the rise as light.

[Which three directions carry information?](SPREAD.md)
· [Reader](spread.py) · [Fits and pairs](spread_time.py)
· [Measurements and forecasts](spread_time.json)
· [Proofs](Fringes.lean) · [Checks](test_spread.py)

## 1 · Operations and 2a · what is measured

Use the same compensated choices and two verified inboxes as
in the [hidden sign comparison](SPREAD.md). Here the sign of
each decision is disclosed. Select every choice with at least
20 subsequent active measurements through origin write 56.
Keep at most 40 labels beginning one write after the decision.
Omit the two incident corners. For a detector $h$ steps from
the nearer endpoint, use lags $t\ge h$ counted from that first
label. This is a support constraint from the local repair.
The [first allowed change](RELAY_GEOMETRY.md) can be too weak
to measure.

| History | Decisions | Last decision write | Projected readings | Distinct loop reports |
|---|---:|---:|---:|---:|
| L2-6093 | 16 | 24 | 86,110 | 8,083 |
| L2-7093 | 19 | 36 | 89,635 | 8,208 |
| L2-8093 | 22 | 34 | 109,786 | 8,228 |
| L2-9093 | 8 | 14 | 38,928 | 6,021 |

Compute two conditional loop forecasts $p,q$ from the settings
and gain ledger with the actual and reversed decision, keeping
all the other choices. The reader gets its orientation from the
calibrated law. Remove the part of $(p-q)/2$ parallel to $p+q$
and normalize the remainder to a unit vector $u$. Read
$x=u\cdot Y$ from the original four quadratures. When the
remaining length is below $10^{-4}$, use the disclosed sign
times a fixed quarter turn in each pair of components of the
normalized common vector. A second unit vector perpendicular
to $u$ and the common vector gives the transverse control. Its
ideal response is zero apart from the small fallback region.
The reader never substitutes the length of the calculated
difference for an observation.

The two deliveries can repeat the same data. Several launches
can use the same detector. For any linear score $\sum_i w_i x_i$
first add the signed vectors on each unique original report $r$.
The conditional variance is

$$
3\sum_r\left\|\sum_{i\ {\rm using}\ r} w_i u_i\right\|^2 .
$$

This treats the disclosed settings as given. The error accounts
for meter noise. Unknown calibration errors, variation between
preparations and exploration of these histories have separate
effects. The analysis is retrospective.

## 2b · Which clock and which distance?

Homes 0 and 319 agree on the active reports and their origin
labels. The [Spindle hand](CLOCK.md) has low angle $\pi/6$ and
high angle $(3+\sqrt5)\pi/12$. The reference proportional to
$3^{-G}$ assigns $\pi/(6\log 3)$ of modular time per free turn.
To compare emission dates across homes, **assume** a common
initial epoch and equal proper periods. Then the first possible
source report for decision write $k$ has label $k$ relative to
write 1. The detector label is $k+t$. No delivery time enters.

For angular distance use the smaller angle $\theta$ to an
endpoint of the contact on the supplied round chart. Try
$D=\theta$, the chord $2\sin(\theta/2)$, and the contact step
count $h$. A chord is the straight spatial distance between
two points on a unit sphere in a flat three-dimensional slice.
It assumes both points have that radius. None of these choices
measures depth.

## Can an observer predict the response at other launches?

Fit histories 6093 and 7093. Keep the settings of 8093 and 9093
for their analyser and reserve their actual readings for scoring.
At growth $g$ per write and path scale $s$ at label 8, use the
exponential chart's flight formula as a proposed **shift**
of a smooth rise,

$$
T=-g^{-1}\log(1-gsD e^{g(k-8)}),\qquad
m=A/(1+\exp(-(t-b-T)/w)).
$$

At zero rate $T=sD$. If the logarithm has no positive argument
set $m=0$. A common latency $b$ and width $w$ allow detections
before and after the half-height point. The fitted curve does
not impose zero response before $T$. Compare every curve on
the same support. For a clock alone set $D=0$.

Fit by least squares on individual projected readings. At zero
growth the arc fit has amplitude 0.64038, latency 13.16026,
width 3.81443 and slope 11.07544 writes per radian. Thus the
half-height labels at half a radian and at 1.5 radians are
18.70 and 29.77 writes after the first source reading.
The shift is a prediction about the strength of the comparison.

| Alternative on the two held histories | Extra squared error over steady arc | Noise SD |
|---|---:|---:|
| Clock alone | 3,255.94 | 216.37 |
| Use the opposite angle in the steady arc fit | 10,891.71 | 420.88 |
| Steady contact steps | 53.93 | 26.58 |
| Steady chord | 56.76 | 26.12 |
| Arc with $g=+0.0025$ | 6.35 | 8.70 |
| Arc with $g=-0.0025$ | 3.75 | 8.75 |
| Arc with $g=+0.02$ | 312.70 | 66.41 |
| Arc with $g=-0.02$ | 284.81 | 68.73 |
| Full conditional response | −5,123.98 | 364.78 |

For predictions $m,n$ the difference of the two squared errors
has linear weights $2(m-n)$ up to sign. Use the variance above.
The full response uses $u\cdot p$ as a **forecast** and wins by
a large margin. The simple travel curve has detectable errors.
It describes an average tendency, with no exact metric implied.

## How much can a change of distance hide?

**Drop the shape of the rise and the speed calibration.** On
each settlement at each fixed lag allow a different unknown
response function. Ask whether its conditional mean decreases
or stays equal as the log separation at emission increases,

$$
L_i=\log D_i+g k_i .
$$

This is an additional hypothesis. A signal with a sharp moving
peak, different source strengths, varying clocks, or a distributed
bulk detector may violate it in any geometry. Exponential expansion
alone does not entail this monotone response.

At a trial rate $g$, find pairs in the same settlement at the
same lag with $D_j<D_i$ yet $L_j>L_i$. If the true rate is $h$
with the same sign and at least as large in magnitude, the
difference of log separations increases by $(h-g)(k_j-k_i)\ge0$.
The mean of $x_j-x_i$ must then be at most zero. This is the
[finite implication](Fringes.lean) in Spindle.Spread.ordered.
It works separately for growth and contraction.

**Weights.** Use the rough rise seen in exploratory four-write
bins to favour informative comparisons. Start with a logistic
curve of width 5 and half height at $12+3.5D/s_0$, with
$s_0=1$ for step counts and 0.29 for arc or chord. At each
lag sort by $L$ and fit the nearest nonincreasing sequence to
these trial values by least squares. From the residual pair
negative and positive mass in order. Keep only pairs that pass
the inequalities directly, with a log gap above $10^{-8}$.
Pool the weights across the four histories and normalize the
positive weights to sum to one. The order implication holds
for **any** fixed nonnegative weights on such pairs. The
statistical calculation conditions on this choice of reader.

The table gives the observed mean difference divided by its
noise standard deviation. Large positive values disagree with
the proposed order. Read $g$ as fractional log growth per
assumed common proper period.

| Trial rate | Chord | Arc | Steps |
|---:|---:|---:|---:|
| +0.0025 | 1.67 | 1.15 | No pairs |
| −0.0025 | 1.27 | 1.10 | No pairs |
| +0.005 | 4.05 | 3.14 | −1.50 |
| −0.005 | 3.26 | 1.73 | 2.44 |
| +0.010 | 7.51 | 5.60 | 3.22 |
| −0.010 | 7.44 | 5.32 | 5.92 |

The [full table](spread_time.json) includes both signs at 0.02
and 0.05. For a fixed family of 30 one-sided Gaussian comparisons
the 5% Bonferroni threshold is 2.936, rounded up. Under the
exact response hypothesis this rules against magnitudes of
0.01 or greater on all three rulers. The threshold allows for
this grid. We already knew the histories and inspected early
bins. A prospective significance claim would need a fresh test.

**How sensitive is that conclusion?** If each mean may depart
from the curve by $\epsilon$, the contrast can reach $2\epsilon$
([Spindle.Spread.weighted](Fringes.lean)). For the chord at
$g=0.01$ the contrast is $0.08318\pm0.01107$ in meter units.
Allowing just 0.0254 per report can absorb the discrepancy at
the stated threshold. On the step ruler about 0.0024 suffices.
These bounds concern a specific comparison. They show how
little control over directional and source variation would
undermine a physical inference. The measurements establish no
bound on an arbitrary cosmological expansion rate.

## Where the spacetime inference stops

The [comoving clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
needs common optical coordinates with balanced null directions,
a link from each clock to the limiting current, and matched clock
rates or free fall. It also needs the specified positive growth
comparison. A directional response after a repair supplies none
of those timing identities by itself.

The [alternative using the observer's sky](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2093)
asks whether a change of centre shifts the same delays by the
projection of a displacement while preserving the gain. It
also requires the central covariance comparison under dilation
and a common interval calibration. The two disjoint portions
of the sky here test recovery of decisions. They give no
measurement of that shift. The shared delivery of a report
leaves its original label unchanged. An independent test must
identify the same signal on the two observers' own clocks and
predict the shift at other bearings.

The [central gravity theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2903)
uses a particular source and area response on the calibrated
construction. No equality of that response with the measured
directional gain was assumed or found here.
