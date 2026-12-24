# Can detector timing imitate a change of range?

**A fixed shift of even one report is distinguishable. A spread
of responses over several reports leaves room for drift.**
These comparisons use the [fourteen paired Spindle settlements](README.md)
and their two [concealed transmissions](../paired_signals/README.md).
The final law has not been found.

[Design](DESIGN.md) · [Meters](meters.py) · [Inversion](bounds.py)
· [Measured bounds](calibration.json) · [Tests](test_registration.py)

## 2a · Three readings of one settlement

Homes 0 and 319 compare the same deliveries. For each transmitter use
its two reported decisions in turn. Match 48 subsequent labels at
each origin. Use corners one to three steps from the contact for the
near group and seven or more for the far group. These are addresses
on the delivered network. Include homes with all three corners inside
the group and contacts with both corners inside it.

Use the [central electric balance](../../unison_loom/BALANCE.md)
with signs in the lower home's convention. Let \(D\) take outward
sums and \(B\) take the oriented loop difference with weight
\(2/m\) on a ring of length \(m\). Thus \(DB=0\). The lower
end receives the signed gain \(f\). The mean opening \(o_t\)
and closing \(c_t\) read the electric levels before and after
that gain. The two imaginary loop reports give
\(z=(2\,\Im\mathrm{tr}_3-3\,\Im\mathrm{tr}_2)/5\).

Under the [declared meter calibration](../../unison_loom/law.py),
condition on preparations and the **differences** of the two openings.
These determine the transfers and the choice of pairs. The opening
means, closings and loop readings have independent Gaussian errors
with variances \(3,3,3(13/25)\), respectively. The two legal service
orders agree. The receivers check both copies and count each once.
The interval calculations use these error laws.

* **Charge.** Compare the outward sums of \((c_t+o_{t+1})/2\) with
  cumulative gains at each home. Keep 47 levels. Multiply both
  columns by the inverse Cholesky factor of \(DD^\top\) restricted
  to the selected homes. The electric errors have covariance
  \(1.5 I\). The recorded transactions have no meter noise and
  serve as guides.
* **Force.** Compare \(X_t=f_t-c_t+c_{t-1}\) and \(Y_t=Bz_t\).
  The guide \(f_t-o_{t+1}+o_t\) has independent measurement
  errors. Smooth that guide alone with \((I+3LL^\top)^{-1}\)
  for the first difference \(L\). Both differences stay inside
  the 48 reports. This leaves 46 labels.

### What offsets fit?

On each send, group and comparison allow a free positive gain \(1/s\),
a constant offset per meter per settlement and a common distribution
\(p\) on the thirteen integer offsets from −6 through +6. Test

\[
  s\,\mathbb E X_t=b+\sum_j p_j\mathbb E Y_{t-j}.
\]

A later electric reading has positive offset. Use zero-based indices
7 through 40 in the window, so all proposed offsets use actual reports.
Repeat with \(X_{t-1}\) in place of \(X_t\). Shift the entire output
reading, including its recorded transfer. No value wraps around.

Centre each shifted guide in time, separately per meter. Use those
thirteen projections, their differences from the central guide and
the six left-right differences. Where the guide Gram matrix is well
conditioned also solve with the five vectors \(1,j,|j|,j_+,(-j)_+\).
All these choices use the guides alone. For projection \(w\) the
constant disappears. Write \(m=\langle w,X\rangle\) and
\(F_j=\langle w,Y_{t-j}\rangle\), stacking the fourteen preparations.
For charge \(\sigma_x^2=1.5\|w\|^2,\sigma_y^2=0\).
For force \(\sigma_x^2=3\|L^\top w\|^2\) with both end terms
and \(\sigma_y^2=3(13/25)\|wB\|^2\). The same closing enters adjacent
differences with opposite signs.

For a true response the residual \(sm-Fp\) has mean zero and
variance at most \(s^2\sigma_x^2+\sigma_y^2\). Each shifted input
has the same standard deviation. The triangle inequality and
\(\sum p_j=1\) give the bound even for perfectly correlated shifts.
Use the normal two-sided cutoff at risk \(0.001\) divided by the
number of projections. Only the true response needs coverage.
This gives simultaneous tests within each comparison.

For a single offset multiply the inequality by \(1/(1+s)\).
Each signed excess over the allowed error is concave in
\(s/(1+s)\). Reject an interval only if the same excess is
positive at both ends. Retain unresolved cells after 28 divisions.
For a mixture, upper-bound the error norm by a straight line
between bounds on \(s\). The initial upper bound comes from
\(s(|m|-a)\le\max_j |F_j|+b'\) with \(a,b'\) the two errors
times the cutoff. Tighten this three times. Linear optimization
then gives outer bounds for the moments. The code checks the dual
weights on the simplex and the bounded gain coordinate and pads
the objective by \(10^{-7}\). These are numerical bounds.

| Send | Group | Charge mean offset | Force mean offset |
|---|---|---:|---:|
| First | Near | −1.52 to 1.52 | −2.10 to 1.88 |
| First | Far | −1.13 to 1.03 | −2.92 to 2.13 |
| Repeat | Near | −2.01 to 1.68 | −2.84 to 2.62 |
| Repeat | Far | −2.08 to 1.31 | −2.64 to 2.88 |

Every single-offset test retains only zero. Every displaced control
retains only +1. The standalone Collider gives the same decisions.
The mixture test allows a change in far minus near mean offset of
−6.28 to +5.95 for charge and −9.48 to +10.51 for force. These
four-panel bounds each cost at most 0.004 by the union bound.
The repeat force panels have no finite upper gain bound in this
relaxation. A common shift of both instruments is invisible.

## Can each meter read the message?

The [force reader](signals.py) uses the same concealed alternatives
as the [four-quadrature test](../paired_signals/choice.py).
Take the difference of the two predicted forces perpendicular to
their sum and normalize it within the band at each lag. Omit a
half-difference of norm below \(10^{-4}\). Unlike the meter
calibration, this decoder needs a prediction of the field to point
the detector. The contact transmitting the concealed choice is
outside both groups. The disclosed transfers on the measured
contacts are identical on both alternatives.

Read both projections over lags 2 through 48. Multiply by the
actual sign only at scoring. Under no information the hit count
has the fair binomial upper tail. The table gives hits out of 14,
signed sums in noise standard deviations and outer intervals for
the centroid of the expected signed sum. For label vector \(t\),
trace \(x\) and error covariance \(V\), retain \(u\) when

\[
 ((t-u)^\top x)^2\le z_{.9995}^2(t-u)^\top V(t-u).
\]

Here \(t-u\) subtracts the same scalar from every label. For the
electric projection the diagonal of \(V\) per sphere is \(6\|w_t\|^2\)
and the adjacent element is \(-3w_t\cdot w_{t+1}\). The loop
projection has independent errors of variance
\(3(13/25)\|w_t B\|^2\). The two errors are independent conditional
on the same settings. The chi-square comparison of the pooled
difference uses their sum on the active lags.

| Send | Group | Electric hits | Electric Z | Electric centre | Loop hits | Loop Z | Loop centre |
|---|---|---:|---:|---:|---:|---:|---:|
| First | Near | 14 | 15.10 | 29.64–37.11 | 14 | 26.43 | 31.99–36.01 |
| First | Far | 12 | 6.65 | 37.20–57.55 | 14 | 12.11 | 38.17–46.07 |
| Repeat | Near | 14 | 13.17 | 30.15–38.94 | 14 | 23.19 | 31.81–36.40 |
| Repeat | Far | 14 | 7.40 | 34.97–49.34 | 14 | 11.74 | 38.47–46.57 |

Each test uses risk 0.001. The 12 hits have tail 0.00647 and
miss this threshold. All 14 give 0.0000611 or less. Equality
of the pooled traces survives all four comparisons, with tails
from 0.435 to 0.774. The [standalone and reference readings](transmissions.json)
give the same hit counts. Signed centroids can extend outside the window.

## 2b · What would establish a change of range?

The two loop separations are positive in these pooled projections.
Their change admits both signs. The earliest distant terms can
vanish by the forecast cutoff itself. The detector weights change
with lag. Neither a centroid nor the first included term fixes
the first arrival. Even a perfectly registered pair of instruments
can see different pulse shapes from a source at fixed range.
A ranging claim needs matching flight events, their clock
calibration and a test of the source's motion. The bounds on
relative meter delays alone cannot correct a signal centroid.
