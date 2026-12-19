# Can repeated signals separate travel from waiting?

**The receivers can distinguish a directional response.** On
Unison Spindle L2-9093 the difference between two groups of
loop meters is 6.48 detector standard deviations in the predicted
direction. The first transmissions carry most of it. The repeats
alone give 1.23. The first possible effect at any single meter in
this comparison is below 0.024 standard deviations.

**Two transmissions from each of two contacts constrain a proposed
clock even if each launch waits an arbitrary time.** Allow each
receiver its own epoch, period and fixed reporting delay. If the
calculated first effects track light within half a local write,
the relative periods in a static chart on L2-7093 can differ by
at most a factor of $25/23$. The hand readings challenge the direct
modular conversion in both a static de Sitter patch and an
exponential comoving chart. Which events actually time light,
and which hand turns measure proper time, remain open.

[Reader](repeated.py) · [Checks](test_repeated.py) · [Finite inequalities](Repeated.lean)
· [Directional analyser](SPREAD_TIME.md) · [Reciprocal timing](RELAY_PERIOD.md)

## 1 · Two choices at the same contact

Use the [Spindle deliveries](manifest.json) to 0 and 319 on the
four 320-home settlements. The LF manifest SHA-256 is
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Both inboxes must agree with the pinned receipts. Use each active
origin report once through write 52 or settlement, whichever
comes first. A local label identifies an appointment in a journal.

| L2 run | A contact and homes | A decision writes | B contact and homes | B decision writes |
|---|---|---|---|---|
| 6093 | 474 at 301, 303 | 3, 31 | 10 at 184, 196 | 7, 31 |
| 7093 | 289 at 160, 163 | 15, 39 | 454 at 285, 287 | 15, 37 |
| 8093 | 83 at 70, 76 | 5, 19 | 144 at 162, 177 | 5, 15 |
| 9093 | 134 at 277, 285 | 2, 12 | 94 at 81, 92 | 3, 13 |

Each [odd decision](ROUND_TRIP.md) can reverse the extra unit
on one contact. Its next visit compensates exactly. These four
choices per history were selected retrospectively on transaction
words and incidence for separated dates and opposite arrival leads.
They extend beyond the matching used in the original comparison.
Under both legal service orders the tests reconstruct all 16
allocations. They check every other transfer and every stopping
flag through the window. The actual decisions are disclosed.
The alternative readings are forecasts.

For decision write $k$, the two affected loops first carry the
change at $k+1$. A remote loop $d$ corner edges from the nearer
one can first respond at $k+1+d$. Use receivers one to seven
edges from **both** contacts. Compare A's first transmission
with B's first and A's second with B's second. A meter joins
group J if A leads by at least two labels both times. It joins
K if B does. The smaller of the two leads is $l$. The reader
lists the loop addresses and checks zero earlier dependence
and a numerically resolved first change under each reversal.
A separate search through home lists checks the distances.

## 2a · What the receivers can distinguish

For each transmission use the [projected loop reading](spread.py)
through at most 40 writes from $k+1$. Subtract the average in K
from that in J for A, reversing the subtraction for B. Weight
each difference by the positive part of its prediction from the
settings and transactions. The analyser and weights use no measured
loop answers. Add coefficients on each original quadrature **before**
taking the norm. Under the calibrated independent variance-three
errors the standard deviation is $\sqrt3$ times that norm.
Use the same weights on the transverse analyser as a control.

| L2 run | J, K meters | First pair | Repeats | Joint | Predicted joint | Transverse |
|---|---|---:|---:|---:|---:|---:|
| 6093 | 29, 0 | — | — | — | — | — |
| 7093 | 13, 30 | 2.57 | 0.69 | 2.62 | 3.62 | −0.30 |
| 8093 | 2, 29 | 2.28 | 2.82 | 3.37 | 2.65 | 0.11 |
| 9093 | 44, 21 | 6.64 | 1.23 | 6.48 | 5.39 | 1.97 |

Each column uses its own noise units. The two dates reuse records.
The joint score tests a weighted difference of responses. Gain,
dispersion and delay can all change it. Exploration also included uniform weights and comparing A and B
within each receiver group. Those choices can change the contrast.
These are retrospective contrasts with supplied detector calibration.

**Does the full predicted response arrive on the right labels?**
For one decision let $p,q$ be the four-component forecasts on the
recorded and reversed branches. On all selected meters keep
$(p+q)/2$ and shift $(p-q)/2$ by one, two or three labels in
either direction. Fit one unrestricted real multiplier on the
shifted part by least squares. Pad the unknown past by the zero
response before the decision. For an advance drop the unavailable
tail from both scores. Compare the recorded forecast to each
shift by subtracting squared errors and dividing by six.

| L2 run | Log gains over reversing one decision | Smallest log gains over its six shifts |
|---|---|---|
| 6093 | 294.35, 14.98, 140.31, −0.17 | 33.79, 1.17, 15.49, −2.12 |
| 7093 | 84.87, 1.19, 152.34, 0.66 | 10.95, −2.41, 19.73, −1.29 |
| 8093 | 139.58, 15.84, 283.66, 167.52 | 12.09, −2.84, 30.14, 17.58 |
| 9093 | 454.71, 61.31, 286.35, 31.63 | 52.45, 9.12, 39.37, 2.01 |

Order is A first, A repeat, B first, B repeat. Every gain uses
the original reports. Keep the tests separate. On 8093 a decision
is distinguishable even though a shifted response fits better.
Across all 16 reversals, retaining only the first possible effect
at each meter gives absolute log gains below 0.06. The full
waveform can distinguish timings that the first effect cannot.

## 2b · What would follow if those events time light?

A home uses its incident loop with largest $l$, breaking ties
by local face order. Keep $m=l-W>0$ with $W=1$ or $3$.
Require at least one such home on **each** side. This removes
6093 at both widths and 8093 at the wider one. The receiver
list is fixed before scoring the hands.

Make the following timing hypothesis. Each contact sends twice
from one fixed location. Each launch may wait independently
before sending the signal common to all receivers. Each receiver
has a fixed location in the tested chart, its own offset and a
positive constant period $P_j$. Its reported label $n$ gives an
arrival at coordinate time

$$
T_j(n)=b_j+P_j(n+\epsilon),\qquad |\epsilon|\le W/2 .
$$

The arbitrary $b_j$ absorbs its epoch and any fixed reporting
delay. Use the same receiver calibration for both directions.
For each source and receiver assume a fixed direct optical path
in the relevant coordinates. The two arrivals therefore span
the same optical interval as the two actual launches. Neither
the launch dates in physical units nor the paths need be known.
The [Lean checks](Repeated.lean) cover the cancellations,
interpolation and finite inequalities below.

### Static chart

Set light speed to one. For each source with decision gap $g$
the same launch interval lies in $P_j[g-W,g+W]$ for every
receiver. The largest $g$ bounds every period ratio by
$(g+W)/(g-W)$. This refers to coordinate periods. Comparing
proper periods also requires redshifts.

Take any $j$ in J and $k$ in K. At $j$ the first B signal
arrives at least $P_j m_j$ after A. At $k$ the reverse lead is
at least $P_k m_k$. Add the leads. The unknown difference
between launch times cancels. For static optical distances,

$$
P_j m_j+P_k m_k
\le D_{Bj}-D_{Aj}+D_{Ak}-D_{Bk}
\le 2\min(D_{AB},D_{jk}).
$$

Both upper bounds use the triangle inequality. Hence for **any**
common centre $O$, either all J homes satisfy $2D_{Oj}\ge P_jm_j$
or all K homes satisfy their corresponding bound. One failure
on each side would violate the inequality via $O$.

In a regular static de Sitter patch the [clock and echo relation](RETURN_REDSHIFT.md)
gives the local rate factor $\operatorname{sech}(HD_{Oj})$.
Under the proposed direct modular conversion the low hand angle is
$P_j H\operatorname{sech}(HD_{Oj})/b$ with $b=2\pi/\log 3$.
Since $x/\cosh x\le0.663$ for positive $x$, at least one entire
group has angles bounded by $2(0.663)/(b m_j)$. This allows
arbitrarily fast central rates.

### Exponential comoving chart

Let $a(T)\propto e^{HT}$ and $h_j=|H|P_j$. Light spans a fixed
comoving path in conformal time $\int dT/a(T)$. Let $I_A,I_B$
be the positive conformal intervals between launches at A and
at B. They can differ. The receiver estimates of each must agree.

In expansion, at $j$ in J, each A arrival precedes the
corresponding B arrival by at least $P_jm_j$. Interpolate
linearly between first and last arrivals in coordinate time.
At every common fraction the same lower bound holds. Thus
the conformal speed at A's arrival is at least $e^{h_jm_j}$
times that at B's, pointwise along the interpolation.
Integrating on the unit interval and multiplying by the
respective coordinate durations gives

$$
\frac{I_A}{I_B}\ge
\frac{g_A-W}{g_B+W}e^{h_jm_j}.
$$

At $k$ in K the sources exchange roles. In contraction the
later arrival has the greater conformal speed and both ratios
reverse. In either case multiplication cancels both unknown
launch intervals and gives

$$
h_jm_j+h_km_k
\le \sum_{g=g_A,g_B}\log\frac{g+W}{g-W}
\le C=\sum_{g=g_A,g_B}\frac{2gW}{g^2-W^2}.
$$

Count both gaps even when equal. The trapezoid bound integrates
the convex function $1/x$ on each gap interval. Every home with
an opposite partner therefore has $h_j\le C/m_j$. The proposed
comoving low angle is $h_j/b$.

### Test those limits on the signs

Keep every completed active exposure starting at a selected home,
following the [reset and transfer path](CHARGED_FLIGHT.md) to
the sign at the actual destination. Use the period at the origin
for all free turns of that exposure. Keep the two frequencies,
pulses, transport and reset calibration fixed. The charged subset
starts and ends with the same nonzero load relative to one.
This gives no particle species assignment.

Use the [512-cell probability bounds](RETURN_REDSHIFT.md) from
zero through each angle limit. Project the ordinary plus
probability onto that interval. Divide the ordinary probability
of the observed sign by its probability under the projection.
The conditional mean of this factor is at most one for every
allowed probability. Indeed it is affine in that probability and
equals one at the projected endpoint if the forecast lies outside,
or identically one otherwise. Multiply over the conditionally
independent signs. In the static case take the **smaller** log
score of J and K. At least one of the two bounds must hold.
The minimum is valid for either choice of centre.

| L2 run | $W$ | Period ratio at most | $C$ at most | Signs, charged | Comoving log score, charged | Static log score, charged |
|---|---:|---:|---:|---|---|---|
| 7093 | 1 | 1.087 | 0.175 | 769, 284 | 129.87, 34.16 | 25.10, 7.05 |
| 8093 | 1 | 1.154 | 0.346 | 657, 244 | 92.63, 29.58 | 2.41, 0.09 |
| 9093 | 1 | 1.223 | 0.405 | 1,088, 402 | 152.00, 49.61 | 38.09, 10.26 |
| 7093 | 3 | 1.286 | 0.532 | 275, 104 | 34.41, 12.11 | 3.78, 1.25 |
| 9093 | 3 | 1.858 | 1.319 | 554, 197 | 39.93, 16.24 | 4.14, 1.08 |

Each score entry lists all signs first and the charged subset
second. For the 20 displayed tests $\log 400$ gives nominal
joint error at most 0.05 for a fixed family. All comoving
scores pass that threshold. The static comparison loses
resolution on the wider windows. The scores share records.
The nominal allowance covers detector noise under the given
calibration and excludes earlier searches on these histories.

### What can still give the same reports?

* The tests place A and B six units apart on a static plane.
  Give each receiver radii $4+d_A$ and $4+d_B$ and an epoch
  offset of four. The circles intersect since the lags lie
  between one and seven. With unit periods and launch dates
  $k+1$, every timing label fits. Multiplying all distances
  and times by the same positive factor preserves the labels.
* Allow direction-dependent waiting. Coincident stations can
  reproduce every lag with just a separate fixed wait $d$
  on each directed path. Then even the positive lower bound
  on distance disappears.

The signs test a conjunction of the timing assignment, geometry
and hand calibration. A calibrated signal with independently
known directional delay, or a proved relation between the
loop response and optical time, would distinguish these readings.
An elapsed proper time for a travelling charge remains open.

~~~sh
python -B -m model.candidate_laws.unison_spindle.repeated
python -B -m pytest -q model/candidate_laws/unison_spindle/test_repeated.py
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/Repeated.lean
~~~
