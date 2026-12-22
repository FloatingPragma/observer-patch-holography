# Which entropy should the geometry follow?

**At home 8 the first encounter gives a nonzero, exactly balanced
change of record entropy.** A local [curved continuation](CONTRACTION.md)
can realize the corresponding contraction with the recorded clock
and signal comparisons intact. The same comparisons also admit zero
contraction. The first missing physical identification is which
measurement represents the entropy of the chosen ball. The next
is a calibrated area response at matched volume. The law is unchanged.

[Two preparations](DESIGN.md) · [Fixed histogram](RESERVOIR.md) ·
[Analysis](stock.json) · [More readings](registers.json) ·
[Detector control](transverse.json) · [Lean implications](Area.lean)

## 1 · The same comparison on fully settled histories

Use L1 [Latch](../../law.py), 80 homes, ordinary start 202612929.
On the first active write 9 and 11 meet at 63. Then 9 meets 37 at
7 and 11 meets 8 at 61. These are the respective first encounters
of 37 and 8. Read their first words after settlement. The only
possible initial load influences are 9, 11 and the respective
endpoint. The clock is the local order of contacts in that write.
The [proper duration](RETURN.md) is a separate interpretation.

First prepare either all four single or just 9 vacant. Use all
eight orientations of the three paired offers in each preparation.
Then conserve the opening load and even its histogram by moving
the one single among 9, 5, 21, 33, 69. Leave the other four vacant.
The [first cohort](seats.py) and [second cohort](reservoir.py)
each run the Collider through consent. Check the alternate service
order, every receiver's delivery and the original case against
the [ordinary archive](fresh.json.gz).

| Cohort | Settlements | Active writes | Verified deliveries | Longest scheduled write in periods |
| --- | ---: | ---: | ---: | ---: |
| [Two preparations](seats.json.gz) | 16 | 96 | 1,280 | 0.732 |
| [Fixed histogram](reservoir.json.gz) | 40 | 261 | 3,200 | 0.822 |

Times are upper bounds using the [same radial schedule](radial.py)
on every active visit list. The cohorts share eight controls and
one of these is the ordinary history. These are controlled replays,
with common random inputs. There are 48 distinct input cases.
[First tapes](seats.npz) · [Second tapes](reservoir.npz)

## 2a · What 8 and 37 can count

Write 40 for two singles, 30 for a vacancy held by the neighbour
and 28 for a vacancy received. Two independent odd splits choose a
side and a seat. At the unused contact the split of two singles is
fixed. The [law](../../law.py#L124) supplies independent symmetric
errors after fixing the visits. Conditional on each unordered offer
pair, the eight sign patterns have equal weight under ideal sampling.
The following counts come from the delivered words.

| First word at 37 | First word at 8 | All single | 9 vacant | Fixed histogram |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 40 | 8 | 0 | 8 |
| 30 | 40 | 0 | 2 | 8 |
| 28 | 40 | 0 | 2 | 8 |
| 40 | 30 | 0 | 2 | 8 |
| 40 | 28 | 0 | 2 | 8 |

Let $q$ be the probability before service that 9 is vacant. In the
second cohort the five locations of the single are equiprobable
by the [opening weights](../../law.py#L83) conditional on this
five-home histogram, the remaining loads and the opening order.
Thus $q_*=4/5$. The addresses were selected retrospectively to
realize this ratio. The nearby variation changes the preparation
weights, keeping the four alternatives to 9 equally likely. Neither
the histogram nor this variation is forced by the law.

For 8's words in order 40, 30, 28 the number of compatible distinct
37 words is $d=(3,1,1)$. Let $p=(1-q/2,q/4,q/4)$ and
$K=\sum_i p_i\ln d_i$. The
[finite record bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222)
gives

$$
 S_8+K=\ln 5-D_{\rm KL}(p\Vert d/5).
$$

At $q_*$ the distribution is full and
$S'_8=\frac12\ln3=-K'=0.549306$ nats per unit change in $q$.
The [Lean proof](Area.lean) differentiates this specific path.
The gap is 0.001312 at $q=3/4$ and 0.001294 at $17/20$.
Under the ordinary weights conditional only on a single or vacancy
at 9, $q=1/6$ and the gap is 0.257778. Thus the selected equilibrium
matters. The [earlier four-report gate](../../stock/README.md) had
no change under reweighting earlier histories of its fixed class.

## Which other measurements change the answer?

[Read the same 40 tapes](registers.py). The first incoming words
at 5, 21, 33 and 69 identify the location of the single, including
the case when none of them has it. Homes 9, 11 and 37 can report
the three signs of the offer differences. Home 8 also sees the
last sign. No seed or hidden hand state enters these partitions.

| Inside reading at 8 | Exterior reading | Distinct pairs | Full | $S'_8$ in nats |
| --- | --- | ---: | --- | ---: |
| First word | First word at 37 | 5 | Yes | +0.549306 |
| First word | Also location | 17 | No | +0.549306 |
| First word | Also three offer signs | 40 | Yes | +0.549306 |
| First word and own offer sign | Same 40 alternatives | 40 | Yes | +0.202733 |
| Local first write as below | Same 40 alternatives | 40 | Yes | −0.119346 |

* Counting the location but omitting the signs gives $(9,4,4)$
  completions and $(S_8+K)'=\frac12\ln(4/3)>0$.
  Coarsening 37 instead to receipt alone in the original comparison
  gives $(2,1,1)$ and residual $\frac12\ln(3/2)$.
* With location and all signs the exterior distinguishes the 40
  equiprobable preparations. Any deterministic grouping at 8 on
  this panel is then full by counting. This fact alone cannot
  select a physical entropy. For the first word the counts are
  $(24,8,8)$. Adding 8's offer sign gives $(12,12,8,8)$, so the
  slope is $\frac12\ln(3/2)$. The sign alone is fair for every
  $q$. This last slope also applies to the entropy of the word
  **conditional on the sign**.
* For the local first write keep all three visits and words, both
  offers and the close on each edge, the analyser and its outcome,
  and the four readings at each of 8's three corners. There are 11
  groups even after rounding the real offer, close and loop readings
  to two decimals. Move probability from the single at 9 to each
  of 5, 21, 33, 69 separately. The entropy slopes are +0.693147,
  −0.274653, −0.447940 and −0.447940. Their mean gives the last row.
  This comparison includes later encounters and a fixed detector
  noise stream. A different set of homes can be asked for a sign,
  consuming the stream differently. It is a result for these matched
  trials, without averaging over fresh detector draws.

The first word and its offer refer to the same encounter. If both
entropies were assigned to the same ball, variation and area
calibration, the sum of the absolute stationarity errors would be
at least $\ln2/2$ by [discrepancy](Survey.lean). The later write
need not represent the same ball. A choice of entropy needs a
physical reason, for example a derivation of which comparisons
generate the ball's observable algebra.

## 2b · How much independent information would settle one variation?

For a specified entropy slope $s$, matched proper volume and
calibrated $\eta>0$, the one number needed is
$\eta A'|_V=-s$. For a per-trial area meter whose conditional
means within each preparation class stay fixed, this is

$$
 \eta(\bar A_{\rm single\ at\ 9}-\bar A_{\rm vacant\ at\ 9})=s .
$$

For the first word use $s=\ln3/2$. If the conditional area means
depend only on 8's three words, the equivalent contrast is
$\eta[A_{40}-(A_{30}+A_{28})/2]=\ln3$. That extra restriction
matters because among quiet words the vacancy fraction is
$q/(2-q)$. [class_mean_iff and contrast_iff](Area.lean) separate
these hypotheses. A [tight, calibrated bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2479)
relating $K$ to the area on both sides of the reference would
also imply the slope. The full [fixed-volume theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean)
applies when its bounds hold across the admitted variations.

The unchanged metric predicts zero for the contrast. That misses
each nonzero target. A fixed opening histogram does not fix proper
volume. The [clock survey](CONTRACTION.md) gives a separate test of
the area under a specified geometric assumption.

## Try an existing instrument before adding one

On the [two preparations](transverse.py) at each of 8's three
corners use the four real loop components. Reverse offers at 63
and 61 separately relative to the unflipped trial. Form the
parallelogram spanned by the two differences in these twelve
readings. Its area is **0.12927303 in both classes on write one**.
All eight matched first loop panels agree bit for bit. The same is
true for every matched position in the 40 trials. Every fixed
meter using only this panel has zero response to this preparation.

By write two the vacancy to single ratio of detector areas reaches
14.5644. But the measured changes of current already predict both
complex loop differences at all 336 matched vertices to within
$3\times10^{-15}$. The oriented change of gain $b$ multiplies the
two predicted traces before additive noise by $e^{ib/9}$ and
$e^{-ib/6}$. Omitting or reversing the gain misses 24 vertices.
Using only the three reversed contacts misses 14. The [control](test_transverse.py)
uses the common noise to compare differences. This response is
explained on a fixed screen. No conversion of detector area to
proper area has been established.
