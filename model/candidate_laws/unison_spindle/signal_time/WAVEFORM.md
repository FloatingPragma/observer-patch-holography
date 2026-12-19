# Can a shift of the pulse explain the shorter reading?

**A common extra delay of the measured response is too small.**
On 38 settled L2 Unison Spindle histories the far group has
0.97535 times as many reports between [decisions](README.md)
as the near group, by geometric mean. Allow four different
shifts of the predicted signals, one per send and group.
If each shift is a common fraction of the interval at the
source, the two instrument types together give a ratio
between 0.9947 and 1.0081.

Allowing a different spread of delays and unknown gains,
the [test of the mean](#can-the-receivers-test-the-mean-with-every-gain-free)
separates the two readings narrowly on these histories.
It leaves the difference unresolved on 34 separate histories.
The final law has not been found.

**[One change fails even with free gain](#can-the-four-readings-together-explain-every-change).**
On L2-520093 the extra delay for a reliable answer drops
by eight reports. The measured pulses exclude a drop
that large on the tested three-report range.

[Design](DESIGN.md#do-the-received-waveforms-also-shift)
· [Reader](shift.py) · [Common delays](shift.json)
· [Variable responses](mixture.json) · [Tests](test_waveform.py)

## 2a · What the receivers compare

Homes 0 and 319 recover the transfers and meter values
from their matching deliveries. The trial responses and
covariance bounds are calculations on the law. Reuse
all 38 pairs, including the
two incorrect answers at the joint one percent limit.
After both choices are known, flip **one** choice and
its compensation. Hold the other choice fixed. Calculate
the forecast on each branch from the same controls. Call
their average \(B\) and half of true minus flipped \(D\).
The observed data come from one branch. The comparison
gets its waveform shapes from the law. This test reuses
the histories on which the timing difference was seen.

Use each scalar meter at lags 1 to 45. A proposed delay of
\(k\) reports replaces \(D(t)\) by \(D(t-k)\). An advance
of three still fits the 48 reports. Before the launch both
branches agree. On the launch the transfer affects its own
electric closing and the subsequent link update. This contact
is outside both groups. The loops are read before the update.
Thus the response in these columns vanishes through launch.

Allow each column its own constant, multiplier on \(B\)
and signed gain on the delayed response. Keep independent
Gaussian errors of variance three within a test window,
conditional on the transfers and settings. This tests an
**extra shift of the response to a changed transfer**.
The native predicted shapes already differ between sends.
Shifting the entire history or modifying the drive is a
different alternative.

## 1 · How to test a common delay

The [calculation](waveform.py) removes the constant and
\(B\) in each column by orthogonal projection. For a delay
\(k+r\) with \(0\le r\le1\), let \(x,y\) be the projected
responses at integer delays \(k,k+1\). Test the interpolation
\((1-r)x+ry\). Write \(a=x\cdot x,\ b=x\cdot y,\ c=y\cdot y\).
For a segment touching zero take the contrast

\[
 w(r)=\frac{(1-r)(bx-ay)+r(cx-by)}{a+c}.
\]

Reverse its sign on the negative segment. Its dot product
with the proposed response is zero for every gain. On
other segments take the projection of the unshifted
response perpendicular to both \(x\) and \(y\). This
gives the same contrast throughout the segment. Drop
a column on a segment if \(a+c\le10^{-16}\) or
\(ac-b^2\le10^{-8}(a+c)^2\). All choices use the
forecasts alone.

For each of the four groups sum the projections of the
**observed** columns onto their contrasts. Under the
tested delay the sum is centred Gaussian with variance
three times the sum of squared contrast lengths. A zero
contrast retains the hypothesis. Invert the two-sided
test at risk \(0.001/4\). Coverage requires the test at
the true delay to pass. It does not require independent
tests at other delays. The union bound over the four groups
allows overlapping windows. Each row of results has its
own risk budget.

Let \(P_s\) be the number of source reports between sends
on history \(s\), ranging from 32 to 90. Use either a
common delay \(h\) in reports or \(hP_s\) on each history.
Restrict all shifts to \([-3,3]\) reports. Split the allowed
range of \(h\) at each integer crossing on any history.
The summed projection is linear within each piece and its
variance quadratic. For endpoint scores \(u,v\) and endpoint
noise covariance \(V\), the test at fraction \(t\) of this
piece retains

\[
 ((1-t)u+tv)^2-z^2(1-t,t)V(1-t,t)^\top\le0,
 \qquad z=\Phi^{-1}(1-0.001/8).
\]

In the basis \(((1-t)^2,2t(1-t),t^2)\), positive coefficients
exclude a whole piece. Bisect ambiguous pieces and retain
uncertainty at width \(10^{-8}\) in \(h\). The code pads
the coefficients toward retention and allows either adjacent
test at a boundary. A separate calculation by quadratic
roots agrees on 144 endpoints within \(1.8\,10^{-8}\).
All ranges survive in the output, including separated
ones. A synthetic shift of +0.027 source intervals leaves
a second range touching zero. This contrast can miss a
displacement.

### What changes in the readings?

For a station \(j\) use the reference interval \(P_s\)
plus its second shift minus its first. This cancels
any constant delay for that station. Take the geometric
mean of far divided by near. The table gives outer bounds
from the four sets. The first two columns use the original
meter records. For the control, on a separate copy of the
second far window shift only its response by \(0.01P_s\),
retaining the noise. This changes the input to the reader
and is not a new Collider run.

| Meter | Common fraction | Common reports | Added 1% at far repeat |
|---|---:|---:|---:|
| Loop | 0.9940–1.0086 | 0.9935–1.0093 | 1.0042–1.0181 |
| Electric | 0.9874–1.0159 | 0.9865–1.0171 | 0.9975–1.0271 |
| Both | 0.9947–1.0081 | 0.9942–1.0087 | 1.0049–1.0177 |

Every original shift set contains zero. Every control
contains the imposed shift and excludes zero on the
second far response. The electric control still permits
equal intervals after accounting for the other three
shifts. With the alternate forecasts the joint fractional
bounds are 0.9946–1.0080 and the control gives 1.0048–1.0175.
None of the common shifts explains the full decision ratio
relative to the source reference.

## What if every response has a different delay?

Now [allow mixtures](mixture.py) of the seven shifts from
−3 to 3. Within one send, station and history, allow each
column its own probability weights on the shifts, with a
common centroid \(d\) in reports. Keep its free signed gain,
offset and background coefficient. Stack the seven projected
shapes into \(H\) and form two reading directions

\[
 W=H(H^\top H)^{-1}
   [\,\mathbf 1,\ (-3,-2,-1,0,1,2,3)^\top\,].
\]

Applying \(W^\top\) to the observed column has expectation
\((g,gd)\) for column gain \(g\). Weight columns by the
reciprocal of the second reading's variance plus nine
times the first reading's variance. Normalize within each
window. All 63,204 column uses pass the Gram eigenvalue
test in the [design](DESIGN.md#does-a-different-delay-on-every-send-explain-the-marks).
A direct pseudoinverse including the constant and background
as two extra columns agrees within \(10^{-12}\) on every
normalized coefficient.

For the weighted readings \(X,Y\), test \(Y-dX\) using
its full covariance and a two-sided Gaussian test at risk
\(0.001/152\). Bound each centroid by the extremes of the
surviving set. Zero gain is allowed. Subtract the near
change in centroid between sends from the far change.
**No individual history excludes its measured change in
decision gap by these bounds.** The outer range of the
geometric mean ratio is 0.7909–1.2513. It includes both
the measured decision ratio and one. Overlapping windows
may impose further restrictions. Passing these separate
tests gives no construction of a consistent shifted history.

### How accurately would the gain have to be known?

For a different statistic take the mean change of the
far minus near delay in units of the source interval.
Here \(s\) indexes the 38 histories. The signs in order
near first, near second, far first, far second are
\((+,-,-,+)\). With the measured decision lags this gives
**−0.028455**. With the weighted first moments it gives
**−0.000673**. The latter estimates

\[
 T_g=\frac1{38}\sum_s
 \frac{g_{N1}d_{N1}-g_{N2}d_{N2}-g_{F1}d_{F1}+g_{F2}d_{F2}}{P_s},
\]

where each gain is the weighted mean in that window.
Combine the coefficients on each raw answer before squaring
them. In particular, if the two windows overlap, the second
window reuses the first window's final \(45-P_s\) labels.
With variance three per independent reading the two-sided
risk 0.001 interval is **−0.01880 to 0.01745**. The
alternate forecasts give −0.01894 to 0.01732.

If every weighted gain differs from one by at most \(e\),
the change in replacing all gains by one is bounded by

\[
 |T_g-T_1|\le e\frac{12}{38}\sum_s P_s^{-1}<0.28e
\]

for positive \(e\), since each of four centroids has
magnitude at most three. At \(e=0.03\), even the lower
bound −0.01894 moves down by at most 0.0084. This still
excludes the mean change of the decision lags. The
[Lean calculation](Gain.lean) checks the cancellation
and this lower bound for rational inputs. It takes the
statistical bounds and the calibration as hypotheses.

## Can the four readings together explain every change?

**On L2-520093 they exclude a drop of eight reports even
with free gain.** This uses all four residuals together.
The separate outer bounds above allow the drop. The
question here concerns a particular repeated signal.
The mean over histories is a different question.

Homes 241 and 252 send 10 at contact 178 on labels 2
and 52. All three readers answer correctly at the one
percent limit. The first possible near and far decisions
require the following numbers of reports after each launch.

| Meter | Near | Far | Far minus near |
|---|---:|---:|---:|
| Loop | 16, 26 | 36, 38 | 20, 12 |
| Electric | 19, 28 | 39, 40 | 20, 12 |
| Both | 15, 25 | 35, 37 | 20, 12 |

### A test with one constraint

Use the [fixed comparison](DESIGN.md#can-all-four-readings-explain-a-single-change-of-gap)
on the same histories. Let \(d=(d_{N1},d_{N2},d_{F1},d_{F2})\)
be the four centroids on one history. The claim that
the response explains the change of gap \(\delta\) requires

\[
 d_{N1}-d_{N2}-d_{F1}+d_{F2}=\delta .
\]

At the true centroids the four residuals \(Y_i-d_iX_i\)
are jointly centred Gaussian. For the two sends within a
station form their vector \(r\) and covariance \(V\).
The off-diagonal entry counts the original answers present
in both windows. The bands are disjoint. The sum over both
stations of \(r^\top V^+ r\) has a chi-square distribution
with at most four degrees of freedom. Here \(V^+\) is
the inverse on the range. This argument uses the additive
error model and linear readings. The number of independent
seeds enters only the comparisons across histories.

For any vector \(w\), the station cost is at least
\(2w^\top r-w^\top Vw\) on the covariance range.
[The code](joint_delay.py) divides each centroid range
into 300 equal parts and picks \(w\) using the midpoint
of each rectangle. For fixed \(w\) the expression is
concave in the two centroids. Its linear term is affine
and its subtracted term is a squared norm of affine
measurement coefficients. The smallest value at the
four corners bounds the whole rectangle from below.
This inequality holds simultaneously for all choices
of \(w\), including choices made using the answers.

Group rectangles by the second bin index minus the first.
Keep the smallest lower bound in each group. When combining
stations allow two full bin widths of uncertainty in the
difference of these indices. Retain every combination
consistent with the specified gap change. A lower bound
above the cutoff rejects the whole constraint.

At risk \(0.0005/38\) per history the cutoff is 27.886
rounded up. The only individual exclusion is L2-520093,
with lower bound 41.89 rounded down in both calculations.
Also check the eight sets with \(|\delta|\ge j\) for
\(j=1,\ldots,8\), at risk \(0.0005/8\) per set. Membership
uses the predicted decision marks and no noisy meter
answers. Sum the bounds and use four degrees of freedom
per history. For the standalone calculation the results
are as follows. The tests reuse records. The risk budget
of 0.001 covers this family under the stated calibration.

| Minimum change magnitude | Histories | Lower bound | Cutoff rounded up |
|---:|---:|---:|---:|
| 1 | 32 | 171.15 | 198.71 |
| 2 | 20 | 149.67 | 137.89 |
| 3 | 8 | 112.87 | 72.15 |
| 4 | 7 | 111.71 | 66.18 |
| 5 | 6 | 104.01 | 60.07 |
| 6 | 4 | 86.63 | 47.24 |
| 7 | 3 | 62.11 | 40.37 |
| 8 | 2 | 57.22 | 32.97 |

Each rejection concerns the claim that **every** change in
the set is due to the response. The alternate calculation
gives the same exclusions. In the [measurements](mixture.json)
the second lower bound in each pair tests a zero change
instead. All lie below the respective cutoffs. A lower
bound below a cutoff alone cannot prove compatibility.

### A second check without binning the centroids

On L2-520093 the four 45-report windows use disjoint
answers. For the zero centroids the actual cost is 3.537
rounded up. To bound any possible drop, set
\(s=(-1,1,1,-1)\) and
\(b=(-1.40,-1.65,1.50,-10.35)\).
The [rational check](certificate.py) verifies the following
four inequalities throughout \([-3,3]\), using the observed
moments and their covariances from both calculations.

\[
 \frac{(Y_i-tX_i)^2}{\operatorname{Var}(Y_i-tX_i)}
 \ \ge\ 6s_i t+b_i .
\]

The denominator is positive. Multiply through and check
the cubic on intervals of width \(1/20\). Given values
\(p,q\) and derivatives \(p',q'\) at the two ends of an
interval of width \(h\), the four Bernstein coefficients
are \(p,p+hp'/3,q-hq'/3,q\). All exceed 0.0012 on the
rounded inputs. Each reading and covariance entry is
checked within \(2\,10^{-6}\) of its tabulated rational
value. The residual changes by at most \(8\,10^{-6}\)
and the variance by at most \(32\,10^{-6}\). The nominal
residual has magnitude at most eight. The line has magnitude
at most 29. The resulting change of the cubic is below 0.0012.

Summing gives a cost of at least six times the drop
minus 11.90. A drop of eight costs at least 36.10.
Even a drop of 6.64 exceeds the cutoff. Thus **more than
1.36 reports of the observed decrease remain unexplained**
by this delay model at the stated coverage. The bound
allows signed gain changes and different mixtures across
columns with the specified common centroids. Larger delays,
different centroids within a window or a different pulse
shape require other tests.

## Can the receivers test the mean with every gain free?

**On 38 histories the decision gap changes more than the
mean response can explain. The test on 34 separate histories
leaves the explanation open.** Use the same signed mean
in source intervals as above. The gain can vary freely,
including zero. Keep the seven lags and common centroid
within each window. A positive or negative shift concerns
an *additional* delay relative to the predicted shapes.

| Histories | Mean decision change | Pulse mean, standalone | Pulse mean, alternate |
|---|---:|---:|---:|
| Original 38 | −0.028455 | −0.02806 to 0.02635 | −0.02819 to 0.02611 |
| Separate 34 | −0.021982 | −0.07584 to 0.05077 | −0.07544 to 0.05112 |

Bounds are rounded outwards. The original margin is less
than 0.0005 source intervals. We developed the procedure
on these records. The [repeat design](DESIGN.md#does-a-change-of-average-delay-account-for-the-decision-marks)
at `7afba802f` fixes the test for the separate analysis.
On the [288 new paired starts](../registration/LOCAL_TURN.md#replay)
240 have no qualifying pair and 14 lack the full follow-up.
The [34 remaining pairs](repeat_mean.json) give 136 correct
joint decisions. The alternate calculation changes none of
the bounds on decision times. For example, on L2-644093
homes 277 and 285 send 01 at contact 134, reports 10 and
42. The joint decision gap falls from 21 to 19 reports.
The comparison uses no hand sign. The matching Loom fields
give the same readings and count once.

### Why the unknown gain can stay in the test

Index the four measurements on each history with signed
weights \(c=(1,-1,-1,1)/(nP_s)\) for \(n\) histories.
The target is \(T=\sum c_i d_i\). Put \(a_i=g_i-1\)
and \(b_i=g_i d_i\). The [quadratic bound](average.py) is

\[
 F(a,b)=\sum_i\left[c_i(1-a_i)b_i-3|c_i|a_i^2\right]\le T.
\]

Indeed the slack per term is
\(a_i^2(3|c_i|+c_i d_i)\ge0\). This only uses the range
of delays. Reversing the weights bounds the opposite
direction. [Lean](Gain.lean) checks the finite inequality
and the square identity below for rational inputs.

### Correcting for the noise of the two measurements

Stack the measured pairs \((X_i-1,Y_i)\) into \(Z\).
Under the Gaussian meter calibration,
\(Z=m+L\epsilon\) with true means \(m=(a_i,b_i)_i\),
standard normal \(\epsilon\) and covariance \(LL^\top\).
For overlapping sends keep the off-diagonal block from the
shared raw answers. Near and far use disjoint columns.
Write \(F(z)=l^\top z-z^\top A z\). For positive \(t\) with
\(D=I-2tL^\top A L\) positive definite, set

\[
 U_t(z)=tF(z)-\tfrac12\log\det D
 -\tfrac12 w(z)^\top D^{-1}w(z),\qquad
 w(z)=tL^\top(l-2Az).
\]

Then \(\mathbb E\exp U_t(Z)=\exp(tF(m))\). To see this,
use the eigenbasis of \(D\). In one direction let \(v\)
be its eigenvalue, \(e\) the noise and \(r\) the component
of \(w(m)\). The density exponent, after subtracting the
term \(tF(m)\), becomes

\[
 -e^2/2+re-(1-v)e^2/2-(r-(1-v)e)^2/(2v)
 =-(e-r)^2/(2v).
\]

The determinant supplies the normalizing factors.
The [independent check](test_average.py) compares a direct
ratio of multivariate normal densities with this calculation.

For a proposed upper limit \(T\le T_0\), average
\(\exp(U_t(Z)-tT_0)\) at fractions 1 through 15 of 16
of \(1/(2\lambda_{\max}(L^\top A L))\). Its expectation
is at most one. Reject above 4,000 with a log margin of
\(10^{-8}\) and invert by bisection. Using both signs and
both forecast calculations costs risk at most 0.001 per
panel under the stated model for this fixed procedure.
The older exploratory comparisons have no joint selection
guarantee. The [repeat](repeat_mean.py) keeps all qualifying
histories regardless of the signs or sizes of their changes.

## 2b · What remains open?

The common delay test constrains an explanation of the
decision marks on the declared responses. The joint test
rules it out on one history even with different response
delays. The mean comparison with free gains leaves both
zero and the observed change possible on the separate
histories. The present comparison
supplies no common physical duration, stable source period
or transfer from pulse delay to physical distance. It
measures no redshift or expansion rate.

## Replay

Follow the [archive instructions](README.md#reproduce).
The first command produces the common delay measurements.
The second computes the variable response bounds.
Use the [held-charge replays](../registration/LOCAL_TURN.md#replay)
for the separate panel.

~~~sh
p=model.candidate_laws.unison_spindle.signal_time
for option in "" "--varying"
do
    python -B -m "$p.shift" temp/spectra temp/gap temp/signals \
        temp/native/javascript temp/validation temp/receivers "$STANDALONE" $option
done
python -B -m "$p.repeat_mean" temp/held "$STANDALONE"
~~~
