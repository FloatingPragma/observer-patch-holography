# Can a shift of the pulse explain the shorter reading?

**A common extra delay of the measured response is too small.**
On 38 settled L2 Unison Spindle histories the far group has
0.97535 times as many reports between [decisions](README.md)
as the near group, by geometric mean. Allow four different
shifts of the predicted signals, one per send and group.
If each shift is a common fraction of the interval at the
source, the two instrument types together give a ratio
between 0.9947 and 1.0081.

Allowing a different spread of delays in every history
makes the answer depend on the calibration of the signal
strength. **A three percent bound on the weighted gain
would suffice** for the test of the mean change below.
That bound remains to be measured independently.

[Design](DESIGN.md#do-the-received-waveforms-also-shift)
· [Reader](shift.py) · [Common delays](shift.json)
· [Variable responses](mixture.json) · [Tests](test_waveform.py)

## 2a · What the receivers compare

Homes 0 and 319 can each repeat this calculation on the
same delivered records. Reuse all 38 pairs, including the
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

## 2b · What remains open?

The common delay test constrains an explanation of the
decision marks on the declared responses. More general
responses leave the gain calibration decisive. A controlled
change of known strength measured independently at both
groups could test that calibration. The present comparison
supplies no common physical duration, stable source period
or transfer from pulse delay to physical distance. It
measures no redshift or expansion rate.

## Replay

Follow the [archive instructions](README.md#reproduce).
The first command produces the common delay measurements.
The second computes the variable response bounds.

~~~sh
p=model.candidate_laws.unison_spindle.signal_time
for option in "" "--varying"
do
    python -B -m "$p.shift" temp/spectra temp/gap temp/signals \
        temp/native/javascript temp/validation temp/receivers "$STANDALONE" $option
done
~~~
