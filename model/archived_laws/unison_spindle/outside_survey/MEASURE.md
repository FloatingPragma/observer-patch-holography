# What can the four outside partners predict?

**1 · Preparation.** Use the same [two meetings](../reunion_stock/MOTION.md)
on a settled Spindle sphere. A single and a vacancy or double
meet. Before they meet again each side sees two partners. All
four intermediate comparisons preserve both entering loads.
The four partners see what they themselves held. The primary
measurement is a comparison of openings at those four contacts.
The alternative route of the central transfer is hidden.

**2a · Exterior detector.** At an outside appointment, if the
inputs differ, one sign of the opening difference is necessary to
hold the loads. The outside partner can predict which sign this
would be. A partner carrying a double must have the higher
opening. One with a vacancy must have the lower one. For a single,
use the opposite prediction to the discrepancy in this pair.
Let $Y$ be $+1$ for agreement with this prediction and $-1$
otherwise. A mismatch is possible only on an equal input.

Two calibrated readings are available. Compare the partner's
own opening either with the other opening (**contrast**) or
with the last closing reported on this edge (**outside**).
For a blank compare the average opening with that closing.
The [input function](read.py) gives the reader the discrepancy
type, outside entering loads and just the four chosen differences.
All three questions use the same appointments.

* Given a held unequal contact, the contrast sign must agree.
  At equal inputs it is fair under the unpulsed law.
* For the one-sided question the opening errors have variance 6
  each. The earlier closing error has variance 3. All three
  errors are independent with a common signal mean before
  differencing. The correlation of the two differences is
  $6/\sqrt{12\cdot9}=1/\sqrt3$. The orientation of two
  independent standard normal components is uniform, so the
  conditional mean sign for an unequal hold is
  $c=(2/\pi)\arcsin(1/\sqrt3)=0.39182655\ldots$. The mean on
  equal inputs is zero. For the contrast use $c=1$.
* The blank has zero mean on both classes. The opening average
  is independent of the contrast. A separate reading of the
  two openings or a digest that identifies them would change
  the conditioning.

These statements use the calibrated independent Gaussian errors.
Selection uses the transaction word alone. A held comparison with
equal inputs does not constrain its contrast sign anywhere else
in that word. Distinct retained appointments never reuse the same
edge at the same write. No outside noise from the next measurement
enters the current one. We withhold hand signs and separate
analogue reports that might disclose the choices. These are
conditional probability statements under the instrument model.
All observed signs came from the original deliveries.

## Predicting one count from another

Let $J$ be the number of free signs among those four holds. Let
$D$ count mismatches. Conditional on $J$ the law of $D$ is the
sum of independent binomial counts with parameters
$(J,1/2)$ and $(4-J,(1-c)/2)$. Consequently

$$
 \widehat J=4-\sum_iY_i/c,\qquad
 \mathbb E[\widehat J\mid J]=J,\qquad
 \operatorname{Var}(\widehat J\mid J)=J+4(c^{-2}-1).
$$

The estimator can give values outside the range of $J$. In the
contrast case it equals $2D$. This gives a second way to measure
the [boundary count](../reunion_stock/AREA.md) using different
reports. It resembles the outside change of seats in the
[spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2246).

| Archive | Pairs | Actual free signs | One-sided estimate | Contrast estimate |
|---|---:|---:|---:|---:|
| L2 | 18,883 | 39,525 | 40,246 ± 675 | 39,852 ± 199 |
| L3 | 3,223 | 6,656 | 6,629 ± 279 | 6,824 ± 82 |

Errors are one conditional standard deviation. A receiver sees
one settlement. Pooling tests a common calibration across them.

## Hide the route

Orient each pair so $X=1$ gives the larger count, breaking a tie
by placing the discrepancy at the lower address. Write $g$ for
the absolute difference in numbers of like partners. Then

$$
 J=2+g(2X-1),\qquad p_0=\Pr(X=1)=4^g/(1+4^g).
$$

This follows from the [count through the stop](../reunion_stock/MOTION.md).
Put the $2+g$ outside contacts that would be free on $X=1$ first.
The other $2-g$ would then be forced. On $X=0$ the two sets
exchange roles. Each of the 16 possible exterior sign words
has conditional mass $2^{-4}\prod_{i\ \mathrm{forced}}(1+cY_i)$.
The model with route hidden mixes these two laws at $p_0$.
Only the alternative called independent replaces this mixture
by the product of its four single-report marginals.

| Records | Detector | Over fair route | Over reverse odds | Over uniform signs | Over independent |
|---|---|---:|---:|---:|---:|
| L2 | Outside | 72.99 | 313.68 | 1,424.97 | 79.03 |
| L3 | Outside | 11.08 | 43.58 | 263.17 | 15.13 |
| L2 | Contrast | 407.07 | 2,031.76 | 15,556.16 | 6,141.14 |
| L3 | Contrast | 53.92 | 249.17 | 2,662.55 | 1,084.06 |
| L2 | Blank scored as outside | 52.75 | 270.49 | −1,533.91 | −121.51 |
| L3 | Blank scored as outside | 7.37 | 31.90 | −245.15 | −18.00 |

Numbers are log likelihood ratios. The blank is important.
Two wrong models of a blank still give a preference between
them. The uniform control detects that failure. With the
[original threshold](PLAN.md) of 13.37, one-sided readings at
L3 are inconclusive against fair routing. The contrast test
against fairness passes separately on L3-1804 and L3-2804.
See [all results](read.json).

## Predict a separate measurement using the inside report

For this follow-up keep only $g>0$. Give the forecaster the
actual intermediate side from the inside transactions. Withhold
the outside readings. Compare the law for $D$ at that $J$ to
the mixture at the same $g$ with $X$ hidden. This gives a
test of the count itself. Discard which partner disagreed.

| Settlement | Cases | Observed contrast mismatches | Predicted | Log gain from inside count |
|---|---:|---:|---:|---:|
| L3-1804 | 109 | 145 | 142.5 ± 8.4 | 18.63 |
| L3-41004 | 85 | 123 | 109.5 ± 7.4 | 16.37 |
| L2 pooled | 2,797 | 3,712 | 3,676.5 ± 42.9 | 428.31 |
| L3 pooled | 327 | 457 | 432 ± 14.7 | 54.04 |

At the expanded exploratory threshold of 14.06 these two
individual settlements resolve this comparison. L3-2804
and L3-3804 give 10.49 and 8.56. No individual L2 case
clears it. Using the one-sided differences gives 41.02 at
L2 and 7.27 at L3. The matching blank gives −57.02 and
−8.01. [Independent binomial calculation](source_test.py)
and [complete results](source.json).

A weaker forecast discloses just the sign $f=\pm1$ of the
lower central opening relative to its preceding closing,
oriented toward $X=1$. Replace the route odds by
$4^g(1+c_1 f)/(1-c_1 f)$ with $c_1=0.39182655\ldots$.
The central disclosure uses a distinct appointment. Scoring
$D$ on $g>0$ gains 35.29 and 5.09 over undisclosed odds
for the L2 and L3 contrasts. For the one-sided readings
the gains are 2.66 and 0.94. The [full sign word](match.json)
can be more informative about the route than the count.

**2b · Limit.** These predictions exploit conditioning on holds.
The same selection gives the [apparent attraction](../reunion_stock/MOTION.md).
Changing which records are disclosed is not an intervention
on a source. The four partners have established a response in
comparison records. The [area test](AREA.md) asks which additional
hypotheses could turn it into geometry.
