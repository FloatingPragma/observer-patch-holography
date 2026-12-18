# Does the free hand keep the time of the survey?

**2a · The 8,414 signs do not establish a local slowdown.**
At the fixed ordinary clock calibration, applying the endpoint
overlap to the whole write loses 4.67 log units to the unchanged
Spindle hand. Most of this difference is explained by a change
in average speed. Integrating through the write is inconclusive,
and neither prescription resolves local timing once the mean
period has been held fixed.

[Reader](overlap_clock.py) · [All probabilities summarized by history](overlap_clock.json)
· [Independent spectral check](test_overlap_clock.py) ·
[Original clock](CLOCK.md) · [Survey](LABELLED_RULER.md)

## What the clock test assumes

**1 · Repair and 2b · comparison.** Use the same eight settlements,
through active origin write 52 or the earlier stop, as in the
[free hand check](CLOCK.md). Each pair of receiving homes can
reproduce the calculation. Reconstruct the appointment order,
pulse phases, signed transfers and read mask from the settings
and transactions. Withhold all signs, measured loop outcomes,
opening averages and closings. The predictor uses the specified
link equation to calculate conditional means. Only the free
rotation of the hand changes between the alternatives. The
recorded turn precedes the contacts, with transport and reset
as in Spindle. This is a retrospective comparison since the
electrical impulse uses that write's settings.

The nominal low angle is $\pi/6$. With the supplied hand
reference the modular increment would be $\pi/(6\log3)$.
Use the original high-to-low ratio. For home $i$ let $P_i$ be
the sum of the three squared mean impulses on its incident
contacts in this write. The [affinity](LABELLED_RULER.md)
between opposite mixtures of both endpoints, now for the joint
three-contact electric report, is a product by conditional
independence. Test its square root as a rate multiplier,

$$
r_i(s)=\exp[-P_i s^2/(24(1+s^2))].
$$

This tests a **joint** electric clock. The label experiment
averages separate single-contact rulers, a different operation.
Identifying the mixture parameter with a position in a write
and using the product as a conformal factor are additional
hypotheses. Neither is forced by the spatial statistic.

Take the endpoint $r_i(1)$ or integrate $r_i$ uniformly over
$-1\le s\le1$ with measure $ds/2$. Apply this duration once
before the transfers. As controls, use a constant equal to
the average over all home writes on that history, divide each
local duration by that average, stop the free turn, or multiply
the exponent by ten. The average uses no signs. These operations
do not change the actual booking or generate any new outcomes.

## What the signs say

Positive entries favour the nominal hand. Each entry sums
conditional natural log likelihood ratios against the stated
alternative. With no feedback from signs the responses are
conditionally independent. The two histories of a delivered
packet count once.

| Alternative | L1, 989 signs | L2, 7,425 signs | All |
|---|---:|---:|---:|
| Integrated | 0.367 | 0.210 | 0.577 |
| Its constant mean | 0.295 | 0.230 | 0.525 |
| Integrated, unit mean | 0.055 | 0.117 | 0.172 |
| Endpoint | 1.151 | 3.521 | 4.672 |
| Its constant mean | 0.839 | 3.115 | 3.954 |
| Endpoint, unit mean | 0.220 | 1.170 | 1.390 |
| Tenfold exponent, integrated, unit mean | 2.459 | 21.752 | 24.211 |
| Tenfold exponent, endpoint, unit mean | 12.810 | 106.019 | 118.829 |
| Stopped | 210.421 | 1,339.249 | 1,549.670 |

The unit-mean controls were added after observing the fixed-rate
comparison. On L2-6093 the integrated durations average 0.99588
and reach a minimum of 0.92026. At the fixed rate the endpoint
model loses by a likelihood factor of about 107. At unit mean
the nominal process expects gains of only 0.315 and 1.697 for
the two ordinary variants. The signs have limited power there.
The tenfold and stopped controls show that stronger changes are
detectable. These results apply to the specified placements of a
free turn. They do not exclude other clocks or a much weaker
response.

### Can a traveller keep the difference?

The [round-trip comparison](REUNION.md) applies both candidate
rates along a charge's recorded route and at the departure home.
The [hand memory test](HAND_MEMORY.md) checks which information
can survive a measurement between those two meetings.

## Reproduce the comparisons

From the repository root, with NumPy, SciPy and pytest installed,

~~~sh
p=model.candidate_laws.unison_spindle
for part in overlap_power survey_gate label_curvature overlap_clock
do
  python -B -m "$p.$part"
done
python -B -m pytest -q model/candidate_laws/unison_spindle/test_overlap*.py
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/Fringes.lean
~~~

The second clock implementation reconstructs the rotations and
link evolution by spectral decomposition, integrates the whole
interval independently, and compares every predicted sign
probability with absolute tolerance $2\,10^{-7}$. This checks
the computation under the selected detector calibration.
