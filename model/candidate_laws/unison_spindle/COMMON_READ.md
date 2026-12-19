# How much of a signal can both homes keep?

**A clock change alone cannot turn the complete information
histories into time-shifted copies.** The obstruction holds on
all four 320-home Spindle deliveries under the calibrated
two-choice experiment. It allows arbitrary clock functions and
a separate delay for every bearing. The observed log likelihoods
alone are too noisy to prove this ordering. The implication
uses the conditional meter law as well.

**A common reading exists if each home may discard information.**
On 50 held comparisons, both receivers identify every hidden
choice using a matched sequence of local readings. A steady
chart, an expanding chart and a contracting chart allow exactly
the same pairs of local writes here.

[Preparation and measured delays](TWO_CENTRES.md) · [Order test](centre_order.py)
· [Construction](common_read.py) · [Numerical evidence](common_read.json)
· [Finite implications](Fringes.lean) · [Tests](test_centre_delay.py)

## 1 · Preparation and 2a · the observer's binary experiment

Use one concealed [opening choice](TWO_CENTRES.md#1--what-is-given-to-each-receiver)
at a time. After delivery the observer knows the other settings
and can ask whether its own twelve loop outcomes per write
distinguish that pair of preparations. Call the two conditional
mean vectors $p_0,p_1$. The measured log likelihood in favour
of the recorded setting $s$ through local write $k$ is

$$
L(k)=\sum_{t\le k}
\frac{\|Y_t-p_{1-s,t}\|^2-\|Y_t-p_{s,t}\|^2}{6}.
$$

Its mean, the relative entropy of the two Gaussian laws, and
its variance are

$$
I(k)=\sum_{t\le k}\frac{\|p_{1,t}-p_{0,t}\|^2}{6},
\qquad {\rm Var}(L(k))=2I(k).
$$

The two homes have disjoint meters. The function $I$ uses
the response model, even when $L$ can be measured. A signed
observation can fall while $I$ rises. Nothing in this definition
converts information to energy or proper time.

## 2b · A test even if both clock rates are free

For each question $i$ allow any nondecreasing function $F_i$
and any delay $d_i$. Ask if the two homes' information prefixes
can be written

$$
I_{0i}(k)=F_i(a(k)),\qquad
r I_{319i}(l)=F_i(b(l)-d_i).
$$

The two clocks $a,b$ are common to all questions, and $r>0$
is a constant relative gain in information units. This is a
test of a lossless translation of the binary experiments.
It would follow from translating identical calibrated signals
with identical independent noise per matched interval and
common coverage from before their start. Different sensitivities,
local filtering, different access to the past or continuing
drives can break it.

If $I_{0i}(k)>r I_{319i}(l)$ then
$d_i>b(l)-a(k)$. If the reverse strict inequality holds for
$j$ at those same labels then $d_j<b(l)-a(k)$. Thus $d_i>d_j$.
Reversing both inequalities at another pair of labels requires
$d_i<d_j$. This is impossible even if the dates on each clock
are arbitrary. [Spindle.TwoCentres.reversal](Fringes.lean)
checks this implication.

### One example on L2-9093 with equal gain

| Writes at 0, 319 | Opening | Predicted difference in information | Observed difference of log likelihoods | Noise SD |
|---|---:|---:|---:|---:|
| 31, 44 | 12 | +3.91 | +4.79 | 10.76 |
| 31, 44 | 41 | −2.83 | −11.51 | 7.52 |
| 18, 31 | 12 | −3.52 | −0.42 | 5.56 |
| 18, 31 | 41 | +3.90 | +2.02 | 3.12 |

Each line compares two receiver readings on the same question.
The two questions themselves are separate masks. All four
observed signs agree here. Individual differences fall well
within a few noise standard deviations. Other histories include
disagreements. The ordering argument uses the predicted means.

**Allow a range of gains.** For each settlement the
[certificates](common_read.json) cover every ratio from 0.1
through 10 with adjacent intervals. Within an interval use
the same two questions and prefix pairs. The normalized gap
$(I_0-rI_{319})/(1+r)$ decreases with $r$, so check the positive
conditions at the high endpoint and the negative ones at the
low endpoint. Every margin exceeds 0.05 natural units. Thus a
uniform error of at most 0.05 in each unscaled cumulative
information value preserves the reversal. These margins concern
the conditional calculation. They are not confidence intervals
on a single noisy realization.

| Settlement | Intervals | Smallest margin over the cover | Margin for equal gain alone |
|---|---:|---:|---:|
| 6093 | 8 | 0.144 | 1.327 |
| 7093 | 10 | 0.066 | 1.763 |
| 8093 | 6 | 0.060 | 1.223 |
| 9093 | 6 | 0.079 | 1.414 |

An independent check recomputes the endpoint inequalities from
Euclidean norms. It also recomputes the equal-gain witness
forecasts with a second ring traversal and matrix exponential.
The listed values are numerical. The Lean result proves the
implication from strict order, conditional on the inequalities.

## 2a · A largest common binary reading

Fix one mask and any list of write pairs $(a_j,b_j)$ that
increases strictly at each home. Each receiver may form one
linear reading per pair from its own reports through that
label. Centre the reports at the midpoint of the two forecasts
and divide by $\sqrt3$. The errors are then independent unit
Gaussians. The means are $\pm m$, with
$m=(p_1-p_0)/\sqrt{12}$.

Require independent unit errors across dates and the same
conditional means at the two homes for either hidden choice.
The two observers can have the **same distribution** while
recording different numbers. The largest possible common
cumulative relative entropy at every pair simultaneously is

$$
C_j=\min\{I_0(a_j),I_{319}(b_j)\}.
$$

**Upper bound.** The rows giving the outputs so far are
orthonormal in each local record. The sum of squared projections
of $m$ is bounded by its squared length through that date.
Multiply by two to obtain the information bound for each
home. A common value must obey both.

**Construction.** Start with no reserve and $C_0=0$. At pair
$j$ each home needs to emit a reading of squared mean
$q=(C_j-C_{j-1})/2$. Keep one scalar of unused signal with
unit noise between pairs. If its squared mean was $u$, combine
it with all fresh reports through the new local date. Project
along $(\sqrt u,m_{\rm fresh})$, normalized to unit length.
The result $X$ has squared mean $p=u+\|m_{\rm fresh}\|^2$.
The smaller cumulative budget guarantees $0\le q\le p$.

Take a fresh unit direction perpendicular to the fresh signal
by rotating adjacent pairs of components a quarter turn and
normalizing. Use the first fresh axis if the signal vanishes.
Its reading $N$ is independent unit noise. For $p>0$ put

$$
c=\sqrt{q/p},\quad s=\sqrt{1-q/p},\qquad
\text{emit }cX+sN,\quad \text{keep }sX-cN .
$$

If $p=0$, emit $N$ and keep no signal. Orthogonality gives
independence of the errors, including from earlier outputs.
The remaining squared mean is $p-q$. This proves attainment
by induction. The [Lean checks](Fringes.lean) cover the
budget inequality and the scalar rotation. The Gaussian
argument above supplies the interpretation.

The [implementation](common_read.py) uses noise already
recorded by the receiver. Its coefficients depend on both
candidate settings and the calibration at both homes. They
use neither the hidden answer nor the measured loop outcomes.
The log odds for choice one are $2\sum_j\sqrt{q_j}\,y_j$
for emitted readings $y_j$. The [checks](test_centre_delay.py)
verify the row supports, orthogonality and both mean profiles.
The settings can require later delivery. This is a replay
using prefixes of the measurements. The one scalar describes
the signal reserve for one question, with the calibration
already available. It gives no memory bound for a new law.

## 2b · Does agreement select expansion?

Use the 50 held midpoint questions from the
[two-centre trial](TWO_CENTRES.md). Count $t=0$ at each home's
own first write for the trial chart. Test a common wavefront
label $\eta_h(t)+n\cdot r$ with

$$
\eta_h(t)=(1-e^{-ht})/h,\qquad \eta_0(t)=t .
$$

For each write at 0 solve
$\eta_h(t_{319})=\eta_h(t_0)+\Delta$.
Round to the nearest write at 319 and keep increasing pairs
inside the first 44 writes. The tested optical residuals are
at most 0.503 periods. This construction supplies a chart
and a period. It does not measure subperiod arrival times.

- The fitted shift in periods is approximately
  $-3.29+n\cdot(13.40,-14.70,2.52)$. The reversal here negates
  the entire shift, including the offset.
- The round chart uses the [screen calibration](INBOXES.md).
  Take the normalized sum of the three round corner directions
  at each home and multiply by $\sqrt{320\times6\sqrt3/(16\pi)}$
  to obtain $r$. The supplied separation is 12.744 periods.
  Use $\Delta=n_{\rm round}\cdot(r_0-r_{319})$.

| Pairing | Pairs | Retained | Right at 0 | Right at 319 | Both right |
|---|---:|---:|---:|---:|---:|
| Zero shift | 2,200 | 100% | 50 | 50 | 50 |
| Fitted | 1,742 | 86.04% | 50 | 50 | 50 |
| Reversed | 1,742 | 48.96% | 42 | 47 | 41 |
| Round, steady | 1,918 | 91.28% | 50 | 50 | 50 |
| Round, $h=+0.0001$ | 1,918 | 91.28% | 50 | 50 | 50 |
| Round, $h=-0.0001$ | 1,918 | 91.28% | 50 | 50 | 50 |

Retention divides the sum of final common information by
the sum of $\min\{I_0(44),I_{319}(44)\}$ over questions.
Even 100% can discard the stronger receiver's excess. The
questions reuse outcomes, so these sums cannot count
independent bits. Each mask and pairing has its own filter.

For example, on L2-8093 at opening 12 the round shift is
3.7702 periods. The pairs run from writes (1, 5) to (40, 44).
The available totals at write 44 are 43.38 and 34.09 natural
units. The matched reading retains 34.09. The two measured
log odds for choice one are −39.04 and −45.23. Both observers
infer zero, as recorded.

The three round trials give **identical write pairs** for
every held direction. No score on these filtered sequences
can choose among these growth rates. This resolution limit
holds for this pairing rule and these histories.

The [fractional delay test](FRACTIONAL.md) holds the detector
fixed and changes the date continuously. Translation still
fails. Even with perfect earlier calibration the predicted
drift is less than 0.045 of a period in that comparison.

## What would establish the geometry?

The [three scalar comparisons](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2093)
require a change of centre to preserve gain while translating
delays of the same current, dilation invariance of ordered
central pairs, and a common optical and interval calibration.
Changing filters to suit each chart leaves the first comparison
open. A useful next test fixes one phase-sensitive detector
before choosing a chart and predicts the other home's readings
at different delays without changing that detector.

The [comoving clock route](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
also needs common optical coordinates, matched modular clocks
on the limiting current, compatible clock rates or free fall,
and resolved positive growth. The hands measured here do not
establish those premises. Neither result establishes a
gravitational response or identifies a particle.
