# Which part of a repair can supply the entropy reading?

**The unpredictable part of an ordinary transfer has a measurable
electric cost.** A finite first law relates this cost to the
uncertainty of the next load answer. The price applies to that
question on Thread. Charging the entire field energy to those
same answers fails a two-source test. We still need a calibrated
spatial region and an independently identified stress for gravity.

[Measurements and clocks](#2a--the-ordinary-spheres) ·
[Entropy proof](ENTROPY.md) · [Energy and flux](ENERGY.md) ·
[Fixed-volume test](VOLUME.md) · [Two radii](RADII.md) · [Replay](REPLAY.md)

## 1 · What the rule supplies

Each of 320 homes on level 2 has three appointments per active
write. The two homes compare their entering loads and split the
total as evenly as possible. On an odd total the higher of two
fresh offers decides which home keeps the extra unit. Earlier
closing readings can influence the appointment order. We left
[the repair and memory rule](../law.py) unchanged.

Given incoming loads a,b, the gain of the lower address has
conditional mean $(b-a)/2$ before its fresh offers are revealed.
The difference r between observed and mean gain is zero on an
even total. On an odd total it is a fair half-unit of either
sign. The [calibrated quadratic cost](../../unison_loom/ACTION.md#work-and-stability)
assigns $r^2/12$ to this fluctuation. At the fair rule the
conditional load surprise is exactly $48\ln 2$ times this cost.
[Lean](Innovation.lean) checks the split and the work identity.
[A finite family of such decisions](Causal.lean) also has the
same first-order price when the frequencies of the different
encounters change.

## 2a · The ordinary spheres

On each fresh random start, receiver 0 reconstructs earlier
measurements from the reports it has received by seal. It knows
which home wrote each report. One active interval on that
origin's modular reference is $\pi/(6\log 3)$. The measurements
are aligned by paired comparisons. Access at seal does not
give 0 access to distant reports before they arrived.

| Start | Active writes | All comparisons | Odd totals | Measured coefficient ± one standard error |
|---|---:|---:|---:|---:|
| 1892001 | 173 | 83,040 | 4,190 | 1.056 ± 0.078 |
| 1892002 | 60 | 28,800 | 3,332 | 0.918 ± 0.088 |
| 1892003 | 34 | 16,320 | 3,171 | 0.976 ± 0.089 |

**Prediction 1.** The [electric readers](innovation.py) should
recover the fluctuating gain with coefficient one. All three
individual histories distinguish it from zero and reversed
response by the [specified tests](INNOVATION_PLAN.md).
[All results](innovation.json) include the final contact of
every home. This was a follow-up on known starts. The cost
normalization and meter variances are supplied.

**Prediction 2.** In the [original prospective test](PLAN.md)
we covered all loop measurements. Use the first offer differences
and the ordered gains through write t to predict the four real
loop components at each of 162 corners on t+1. Compare 14,904
readings on writes 2–24 separately for each sphere.
[The decoder](forecast.py) rebuilds the link updates from the
paired words. [An independent check](test_ordinary.py) uses
the opposite endpoint, the native recurrence and one write at
a time. Reversing offers on 12 in a separate full run first
changes the predicted loops on 13.

| Start | Squared-error z | Gradient only | Reversed gains | Omit terminal gains |
|---|---:|---:|---:|---:|
| 1892001 | 0.081 | 1,528 | 2,415 | 741 |
| 1892002 | −0.892 | 1,682 | 2,743 | 834 |
| 1892003 | −1.432 | 1,574 | 2,682 | 698 |

The last three columns give [log likelihood ratios](ordinary.json)
in favour of the full predictor. Each exceeds $\ln 900$. Independent
loop errors have variance 3 and never feed back into the offered
differences or order. Conditional on the predictor inputs, the
nine simple Gaussian tests have combined false separation bound
$9/900$ under their respective nulls. The absolute z check uses
the sum of squared standardized residuals minus its expected count,
divided by the square root of twice that count.

The gradient alternative retains every home's net load change.
For incidence D it replaces J by a gradient with the same DJ.
Such a central gradient produces only endpoint phases, which
cancel on every loop. The independent decoder checks the equivalent
zero-current loop prediction. The records resolve circulation.
The last control deletes gains on contacts that are last for
both homes, starting at write 2. These alternatives change
predictions of actual reports. All measured outcomes come from
the complete Thread runs.

## 2b · What is shared?

[The two-radius test](RADII.md) gives a necessary extra
reading for a single-sign source using the flat-ball weight.
If the six words give the smaller entropy exactly, doubling
the radius requires at least one extra bit of entropy response
per unit change of the equal-input fraction. Adding the active
hand answers of every home gives at most 0.5383 bits in the
calibrated predictions for the 19 tested prefixes.


Receivers 0 and 319 sealed identical active records on each
[ordinary start](view/manifest.json). The crossed trials use
a different opening, L2-1552002. There, four homes can have
identical versioned histories through 3 and see a joint field
response on 4 to a distant earlier offer and a local repair.
The [energy calculation](ENERGY.md) separates source work from
the error of a finite field step. A [three-component
response](VOLUME.md) at 110 tests one proposed geometry.
Common detector errors cancel across these controlled histories.
No single observer has all of the different histories in its
inbox. No additional sample size comes from agreement of copies.

For [the spacetime theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2618)
the entropy of **the same region** must measure an independently
calibrated stress component, its fixed-volume area must measure
curvature, and their variations must cancel in the required
frames. [SmallBallPremises](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L102)
and [the finite error bound](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175)
make these obligations explicit. The conditional entropy of
one decision alone does not establish the ball entropy used
in [Jacobson's argument](https://arxiv.org/abs/1505.04753).
Charge continuity leaves the four [stress conservation
equations](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean#L534)
open. No shared metric, expansion, coupling to free motion,
stable particle spectrum or benchmark grade follows here.
