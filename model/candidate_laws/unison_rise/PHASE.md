# Predicting private signs between load changes

**2a · Held comparison.** Can the local detector counts predict what each
home wrote the next time its load changed? In the [main settlement](records/rise/lab.npz)
the 1,280 homes wrote 8,206 signs in 37 complete optical commits. For the
3,949 gaps of at least two commits, the free probe forecast scored 0.128935
mean squared probability error against 0.231298 for a constant phase and
0.292623 for the reversed history. The biased probes scored 0.128976.

[Reader](phase.py) · [Replay tests](test_phase.py) · [Preparation](candidate.py)
· [Private read and reset](../unison/versions.py) · [Spin calibration](ROLL.md#two-readings-of-one-gap)

## Which observations enter

The reader takes the contiguous service interval from release, retaining
original home numbers. It uses the load-triggered signs, four integer success
counts and the calibrated optical width δ. Inactive prefixes, halted service
and seal writes stay outside. On delayed release the idle hand has unit
amplitude ratio even after a reset. The comparison is retrospective. Pooling
assumes the same preparation at matching local ages across homes.

At each age pool each probe setting over 256 trials per home and convert
the success fraction f to mean 2f−1. The free estimate is atan2(Y,X)
in [0,π]. The biased estimate is 5δ·4X/(1−Z) from a separate preparation.
This uses the held gap and the nominal bias. Both are estimated phase
increments. The constant control uses the arithmetic mean of valid free
increments. The reversed control reads the free increments in reverse order.
The private sign values enter none of these estimates.

For a read at age t with last read s, sum increments on (s,t], taking
s = 0 at release. The [negative rotation](../unison/versions.py) gives
mean cos(sum) at even homes and −sin(sum) at odd homes. Predict
P(+1) = (1+mean)/2. Floor both outcome probabilities at 10⁻⁹ by clipping.
An undefined angle, saturated denominator or out-of-branch increment gives
a fair forecast for every gap touching it. No signs are removed. In the main
run 35 free X and 1,281 free Y home counts were 0 or 256. Every pooled age
was usable. The Brier score averages the squared difference between P(+1)
and the indicator of a positive sign.

## A finite test against constant phase

Condition on the read times, release, service stop and probe counts. The
comparison assumes these choices are independent of the private draws and
the private hands are freshly prepared after each read. Every homogeneous
constant phase gives an independent Bernoulli law with one probability per
gap length and axis. Allow **any** such probabilities. For each group with
k positives in n signs fit k/n, even though this uses the tested signs.
The product M of these fitted probabilities for the observed outcomes
bounds every constant-phase likelihood from above.

Let Q denote the product forecast for the held signs from the free counts.
For any null law P, summing P(y)Q(y)/M(y) over sign strings y gives at most
one. Hence the tail probability for a log gain D = log Q − log M at least
d is at most exp(−d) for positive d. This bound conditions on the actual
noisy counts without treating their phase estimates as exact. It tests
stationary reset statistics. It gives no goodness-of-fit guarantee for Q.

| Record | Gaps ≥ 2 | Free Brier | Biased Brier | Constant | Reversed | Free D, nats |
|---|---:|---:|---:|---:|---:|---:|
| rise | 3,949 | .128935 | .128976 | .231298 | .292623 | 299.23 |
| early | 864 | .124870 | .124993 | .314551 | .387883 | 40.59 |
| late | 850 | .129546 | .129500 | .313723 | .375724 | 27.49 |
| positive | 3,949 | .126895 | .126929 | .134884 | .127139 | 29.79 |
| equilibrium | 3,949 | .124737 | .124802 | .124727 | .124747 | −29.98 |
| frozen | 3,949 | .124422 | .124395 | .124429 | .124428 | −26.81 |
| detuned | 3,949 | .128915 | .144278 | .231124 | .292729 | 299.40 |

For the main free comparison the bound is below 1.12 × 10⁻¹³⁰ under the
specified sampling law. Equilibrium and frozen runs give no rejection.
In the positive control reversal comes close. With the transverse bias raised
by 12.5% and its nominal calibration retained, the biased forecast loses
270.41 nats to the free forecast on the same signs. Runs with the same seed
reuse private draw streams. Do not multiply evidence across them.

The common input to the probe and private rotations is supplied by the
[law](candidate.py). The result tests the transfer of measured increments
to actual irregular sign histories. Another varying drive with the same
increment record gives the same predictions. An independently calibrated
proper time, spatial depth and curvature remain separate questions.

Run `python -m pytest -q model/candidate_laws/unison_rise/test_phase.py`
from the repository root. The tests include reset timing, unresolved
settings, an enumeration of a small null and a replay of the records.
