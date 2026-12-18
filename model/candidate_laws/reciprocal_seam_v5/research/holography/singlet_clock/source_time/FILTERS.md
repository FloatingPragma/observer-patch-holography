# Can a single charge predict the exchange reading of two neutrals?

**2a · Yes for independent preparations.** At fork 204,
D measures a charge returning through one filtered neutral.
Those counts predict how often two independently prepared
neutrals give the middle exchange reading. All 240 forecasts
agree across ten filters, four input settings, three axes
and two choices of the second input. Supplying the same
random sign to both neutrals leaves their separate inputs
unchanged and breaks every parallel forecast.

The same charge readings predict the paired clock's rate
ratio in all 120 comparisons. They also give an electric
flight interval consistent with six throughout. The clocks
ask different questions of the same preparation.

[Plan](FILTER_PLAN.md) · [Experiment](filters.py)
· [Counts](filters.json) · [Prediction](invariant.py)
· [Checks](test_filters.py)

## What is supplied and what is held out?

Use the [six homes and registered opening](README.md#which-records-are-shared)
and the [ten existing filters](../../common/settled/skysource/README.md#ten-independently-calibrated-settings).
Use D as sender, J as mirror and the negative single as
probe. Work per ready AC trial, so $q=1$ here. The
polar input is the same one as in the clock comparison.
These are fresh simulations. The single-neutral filter
uses the Collider exchanges. The two-neutral test uses
the [separate release and sign readers](../../common/settled/skysource/paired.py).

* Apply the selected filter to AC with empty helpers.
  A helper hit ends the attempt. On separate copies count
  the pass rate and the probability per attempt of a pass
  and final charge at D for each sender question.
* On other trials prepare the
  [spare neutral at U](../../common/settled/skysource/README.md#preparation-and-records),
  home 1600534729, before choosing the trial. Its four
  transfers succeed with probability .9995831155 on the
  first attempt. Preparation retries precede admission.
  Give the spare an independent sign from the same
  mixture or from its reversal. Apply the same filter to
  both. Compare the exchange signs at DB and AC. The
  middle line is one minus and one plus. Keep both filter
  failures in the denominator. The stored seven bins
  follow the original reader's order.
* On control copies use the **same sign** for both
  preparations before independent filters. An observer
  reading either arm alone has exactly the original sign
  probabilities. No response of the second neutral enters
  the forecast.

## An invariant from the charge scans

After the filter let $p$ be the pass probability and
$c$ the three downstream neutral means multiplied by $p$.
Write the unnormalized two-rail matrix
$R=(pI+c\cdot\sigma)/2$ for these answers. The
[eleven-question calibration](README.md#how-one-charge-reads-the-source)
gives $y=pb+Mc$ on the unshifted field, with no tag at J.
Solve for $c$. The reader receives no filter word, sign
label or filter matrix. Use the same filter's centre
trial for normalization.

The inferred quantity is

$$
 G=p^2-|c|^2=4\det R .
$$

Indeed $R=F\rho F^*$ for the passing filter $F$, and
$\rho=(I+u\cdot\sigma)/2$ on the input. Consequently
$G=G_0(1-|u|^2)$ where $G_0=|\det F|^2$ is the measured
central value. The [joint map](test_filters.py) on the
two rails agrees with $F\otimes F$ up to a common phase
in all ten cases.

The simultaneous DB and AC reading has middle projector
$(I-\mathrm{SWAP})/2$ on the two inputs. With the same
mixture on each, the frequency is
$[(\operatorname{tr}R)^2-\operatorname{tr}(R^2)]/2=G/4$.
An opposite mixture replaces the second matrix by
$F F^*-R$. Since the antisymmetric component transforms
by $\det F$, the reversed frequency is $(2G_0-G)/4$.
This also predicts the
[signed exchange line](../../common/settled/skysource/README.md#why-the-middle-line-works)
in the ready ensemble. With $k=\pi/4$ its score is
$k(G/G_0-1)$. It is a difference of activation prices.

For a shared sign the two pure input vectors are
identical. The common filter preserves that equality
whenever both pass. The middle frequency vanishes, despite
the unchanged single-neutral statistics. This control
tests the transfer from one to two preparations.

## Two times and the cost of dropping failures

The forecast for the paired clock relative to the centre is
$\sqrt{G/G_0}$. It follows from the measured input length
and the [renewal theorem](../../common/settled/skytime/README.md#why-the-square-root-appears).
No clock counts enter $G$. Compare with the twelve paired
tapes of the charge test. Reusing the same tape over the
ten filters tests the transfer of the calibration. It
provides twelve clock recordings.

If the reader instead uses the conditional output
polarization after both settings pass, the square-root
ratio acquires the factor $p_0/p$. This ratio fails in
45 of 120 comparisons. Exactly those 45 have nonzero
polarization along the filter's pass contrast. For the
other 75 the pass rates match. The two explanations are
then tied by this check.

For example, at the X preparation of contrast .75 the
paired ratio lies between .6571 and .6659. At the X−
filter the pass rate is .171875 within .000002.
The unnormalized charge data predict a ratio between
.6608 and .6621. Conditioning on passes predicts between
1.2015 and 1.2037. The electric interval read on those
same flights is between 5.9709 and 6.0281. A fixed filter
acts on the neutral before release, so its overlap factor
cancels from the electric ratio at the two fields.

## Finite precision

Use $2^{42}$ grouped trials for each terminal question,
pass histogram or sign bank. For this comparison use the
[charge experiment's sampling bounds](README.md#uncertainty-and-replay)
with the same separate budgets. There are 240 fringes,
twelve paired tapes, and fewer than 8,192 scalar questions
including the reused pole calibration, pass rates and
held middle frequencies. This gives at least 99% joint
sampling coverage for this comparison.

With frequency allowance $e$, the additional pass
measurement raises the entrywise residual allowance to
$(3+\sqrt3)e$. Propagate the vector radius through
$p^2-|c|^2$ by the triangle inequality. Divide by the
central interval only when bounded away from zero.
Across all trials the largest difference of predicted
and observed middle-frequency interval midpoints is
below .00000146. The widest predicted clock interval
has width below .006. The widest electric interval
has width below .067. These are simulated samples at
the stated resolution.

**2b · Scope.** This identifies a common scalar from
different measurements on a prepared signal. The ten
filters are detector settings. Physical clocks in ten
moving frames, their common region and the conversion
from activation to gravitational stress require separate
evidence. The experiment leaves the absolute rest energy
of a single particle undetermined.

Using the [same environment](README.md#uncertainty-and-replay)
run

```sh
python -m "$m.filters"
python -m "$m.invariant"
```
