# Would the same transfer change a clock?

**The travelling hands distinguish a missed increment.
They give little information about the much smaller
change tested here.** At 136 origins on four 320-home
settlements, the three local loops leave more than
one electrical history possible. The delivered electric
readings pick up a signed kinetic difference between
these possibilities. The following hand signs do
not resolve a shift of one radian per kinetic unit
in the next increment.

[Plan and scope](POLARITY_CLOCK_PLAN.md) · [Source comparison](POLARITY.md)
· [Reader](polarity_clock.py) · [Per-home measurements](polarity_clock.json)
· [Independent checks](test_polarity_clock.py) · [Finite inequalities](PolarityClock.lean)

## 1 · Which difference could change a clock?

Keep the [eight settlements and matching deliveries](POLARITY.md#1--two-legal-histories-through-the-comparison).
Use the first preparation from final delivery. At write
2 retain the known comparison signs and load tuples of
each listener and its immediate neighbours. Also give
the listener the exact three circulations, recovered
from the subsequent imports. This is a retrospective
comparison. Nothing is fitted to a subsequent sign.
Compare the realized transfers J with the conditional
alternatives j at the same circulations. Count each
incident seam once.

The [kinetic term](ACTION.md) of the electric action is
quadratic. To read its change one needs the earlier
field and loop force, even where no load crosses.
Compute the central electric projection y after the
force, setting the entire current gain to zero.
This uses the first contrasts and earlier gain tuples.
The proposed source S compares the realized kinetic
term with the mean over the compatible alternatives.
For \(m=\mathbb E j\) this gives
\[
 S = \underbrace{\sum_e(J_e^2-\mathbb E j_e^2)/12}_{D}
       +\sum_e (J_e-m_e)y_e/6 .
\]
This follows by subtracting the squared norms of
the two kicks with the same background. The [check
by full matrix norms](test_polarity_clock.py) uses
a different implementation. S can have either sign.
It differs from the expected positive spread U in
the [three-loop calculation](POLARITY.md).

For a separate detector estimate replace y with the
average of the closing at write 2 and the opening
average at 3, less J. Its conditional component
variance is \(3/2\). Call the resulting estimate
\(\widehat S\). For the multiplier
\(\sum_h S_h\widehat S_h/\sum_h S_h^2\) form each seam
weight \(W_e=\sum_h S_h(J_e-m_{he})/6\), including only
the listeners h using that seam. Its standard error
is \(\sqrt{3/2}\|W\|/\sum_h S_h^2\). For a control
subtract D from both the prediction and the observation.
One is the expected multiplier, zero removes the tested
contribution. Errors condition on the preparation and
comparison choices.

| Deliveries | Ambiguous origins | Full kinetic term | Cross term alone |
| --- | ---: | ---: | ---: |
| Four L1 | 8 | −1.92 ± 2.36 | −2.22 ± 2.69 |
| Four L2 | 136 | 1.46 ± 0.42 | 1.78 ± 0.48 |

The L1 comparison has little power. On L2 the electrical
test distinguishes a source contrast at the population
level. One listener can have a much less precise reading.
The cross term and full term use the same errors.

## 2a · Follow one increment per origin

Freeze the [L1 phase](CLOCK_FIT.md) at 0.5253441 radians
per active write. On the supplied five-level reference
divide by \(\log 3\) for [modular units](MODULAR_CLOCK.md).
For each L2 origin h find the first sign whose span from
reset through measurement includes its third increment.
A hand can cross to a different analyser at the final
write. For a span of d increments use the same contacts,
analyser and link transport in both forecasts. Replace
\(d\theta\) by \(d\theta-\lambda S_h\), once only.
The coefficient in radians per kinetic unit is chosen
for sensitivity. No gravitational coupling is inferred.

Of 136 origins, 132 have a sign before active writes end.
All 132 hands cross. This sample contains **no stationary
hand comparison**. Home 4 on L2-6093 has three possible
gain vectors. Its S is −0.000112 and its separate reading
is +0.000204 ± 0.000296. Home 7 records its plus sign
at write 119 after 119 increments. Its phase prediction
is particularly sensitive to calibration.

The sign probability is \(b+\Re(c\,e^{-i(d\theta-\lambda S_h)})\)
with b and c from the [contact replay](clock_fit.py).
An independent implementation applies the extra phase
at each origin before exchanges. Through write 60 the
two signed log score differences agree within 0.00001
nat. The table gives natural log likelihood relative
to the ordinary increments. A positive value favours
the change. The common shift matches the root mean
square size of S separately on each prefix.

| Change in increment 3 | 115 signs through 24 | 126 through 60 | 132 total |
| --- | ---: | ---: | ---: |
| Subtract S | −0.164 | −0.188 | −0.187 |
| Add S | +0.097 | +0.120 | +0.119 |
| Subtract S/10 | −0.013 | −0.016 | −0.016 |
| Subtract a common shift | −0.509 | −0.470 | −0.445 |
| Skip this increment | −8.393 | −8.630 | −8.631 |

The comparisons overlap and reuse signs studied in
other clock tests. The last column is a numerical
diagnostic because of [long replay sensitivity](PRODUCT.md).
The bound below needs no phase prediction past 60.

## 2b · Could this comparison distinguish the clocks?

Fix detector settings and the two forecasts. Under the
independent hand measurements conditional on transfers
and contrasts, let L be the sum of log probability
ratios of the shifted forecast to the ordinary one.
At equal odds the optimal decision succeeds with
probability \(1-\mathbb E_0[\min(1,\exp L)]/2\), since
the smaller likelihood at each outcome gives its
contribution to the error. For the prefix through 60,
round each possible summand down to a multiple of
0.00002. Convolve these two-point distributions.
The true sum lies between the rounded sum and that
sum plus 126 grid steps. These give both ends of the
numerical interval, conditional on the input probabilities.
An independent small test enumerates every sign word.

To bound the remaining six signs, consider a phase
difference a. A normalized hand with block weights p
and \(1-p\) has squared overlap
\(1-4p(1-p)\sin^2(a/2)\ge\cos^2(a/2)\).
Common transport preserves it. Squared overlaps multiply
over independent hands. For any measurement the sum of
the square roots of the paired outcome probabilities
is at least the absolute overlap, by Cauchy-Schwarz on
each outcome and the triangle inequality. Applying
Cauchy-Schwarz to the difference and sum of square
roots bounds total variation by the square root of
one minus the squared overlap. Adding the tail changes
the optimal success by at most half this last bound.
No common spacetime or timing of the two receivers
enters this argument.

| Comparison to ordinary | Best success through 60 | Upper limit with late signs |
| --- | ---: | ---: |
| Subtract S | 54.39% to 54.46% | 54.60% |
| Add S | 54.71% to 54.77% | 54.92% |
| Subtract S/10 | 50.42% to 50.49% | 50.51% |

Even allowing an arbitrary analyser for **all** these
hands, success is at most
\[
 \tfrac12+\tfrac14|\lambda|\sqrt{\sum_h S_h^2}.
\]
[The finite proof](PolarityClock.lean) bounds the
lost squared overlap by the sum of squared shifts
divided by four and applies the decision inequality.
Here the sum of squared S on the 132 spans is 0.34432,
giving a ceiling of 64.67% at unit coefficient.
This bound also holds for an unknown common underlying
phase if the other operations stay fixed.

The result limits this clock test. The observer needs
a physical calibration connecting the signed source to
a clock or a range in the same frame. The [two radar
predictions](IMPULSE_RADAR.md) remain compatible with
the records. An energy-dependent phase written into a
hand rotation would supply that response by assumption.
