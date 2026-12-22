# A clock started by a single transfer

**A free transfer can start a beat on the same sign that survives.**
The sender begins on one sharp level. Observer 6 receives a vacancy
or double and counts its own ticks to the next accepted load comparison
with 0. When that comparison leaves the sign at 6, the probability of
another tick on the next question varies with age. The phase advances
by **0.0625 radians per tick**. Its amplitude decays. The first half
cycle raises the probability, the next half lowers it.

The [energy comparison](PAIR_ENERGY.md) predicts this rate in the
declared units. A hand at a fixed home with no signed deviation gives
the **same conditional curve**. This rules out using this reading alone
to weigh the sign. The two records differ in arrival, work and timing.

[Native calculation](cycle.py) · [All probabilities](cycle.json) ·
[Conditional sampler](cycle_sample.py) · [Counts](cycle_sample.json).

## 1 · Which event starts the clock?

On the complete L0 graph place a double at 0, a vacancy at 13, singles
elsewhere and blank edge readings. Give 0 and 6 reserve 3.5, all others
3. Put the hand at 0 in the ground ray $e_0$ and every other hand in
$e_4$. Repeat with opposite signs. No hand has initial coherence
between scores. Release the original [lottery](../SPEC.md).

Require the **first question at each of 0 and 6** to be their common
successful load transfer from 0 to 6. Keep phase answer 4 at 0 and
sum the three work answers. The first turn $U$ creates a superposition
in the triplet of the signed hand. The other hand, now at 0, lies
in the upper doublet. There is no phase projection on the sign.
The total probability of this tagged launch is 0.03762558 for either
orientation, including the setting, both ticks and the phase tag.
Outside questions before the launch cannot change either endpoint.

The launch spends both available halves. The [balanced pair](row_04/CONFINED.md)
survives but cannot roam the sphere. In this excursion the checker
exhausts all 180 addressed settings assuming readiness. There are
48 quiet, 10 refused, 60 stable face and 60 empty reserve settings.
None turns the signed hand. Only the two load settings on 0–6 can
act on it. Every allowed operation at 0 until that encounter preserves
its doublet. Partial readiness leaves the filters in force even on
skipped operations.

## 2a · A prediction for all ages

Count **ready answers at 6 after arrival**, including the one at
the first subsequent 0–6 load question with both ready. Its arrival
tick belonged to the old hand. Call this count $n$. With equal
probability the sign returns or stays. Score the stay followed by
the answer on 6's next question. The stay applies $U^\dagger$ at 6
because the hand changed endpoints. The return and other unmatched
events contribute zero to the unconditional score.

Write $p_0,p_1,d$ for the ready probabilities at reserve 3 of the
ground level, score-one plane and doublet. They are 0.829029, 0.882497
and 0.976410. A proposal touches 6 with probability $11/80$ and asks
for a load comparison with 0 with probability $0.65/30$. Readiness
at 6 precedes the action and has the same law for every setting.
Hence at each ready tick the chance of a successful comparison with
0 is $h=(26/165)d=0.1538585$. This is independent of the preceding
waits even though the hand can change on a wait. Home 0 has constant
ready probability $d$. The probability per opening of a scored hold
of age $n$ is therefore $0.03762558\,(1-h)^{n-1}h/2$ up to rounding.

The measured ground weight just after launch is
$a=(p_1-p_{\rm first})/(p_1-p_0)=0.93569219$, where $p_{\rm first}$
is 6's ready probability on the next question before selecting any
age. A wait rescales the two components by their real wait amplitudes.
Summing over zero or more waits and then a ready answer gives unit
multiplier on the populations. On the off-diagonal entry it gives

$$
\sum_{k\ge0}\sqrt{p_0p_1}\,e^{-i\delta}
[(1-p_0)(1-p_1)]^{k/2}=\eta e^{-i\delta},
\qquad
\eta=\frac{\sqrt{p_0p_1}}{1-\sqrt{(1-p_0)(1-p_1)}}=0.99660144.
$$

This sums the actual instrument over the wait records. No fixed
scheduler time is substituted for $n$. The independent [price and
release readings](PAIR_ENERGY.md) give the candidate value
$\delta=0.0625$. The phase convention relating inverse price to
radians per tick is a law input. Applying the inverse turn and reading
the next question gives

$$
P_n=p_1+(p_0-p_1)
\left[a^2+(1-a)^2+2a(1-a)\eta^n\cos(n\delta)\right].
$$

Erasing coherence at launch removes just the cosine term. This
comparison preserves the score weights, all pre-readout ready and wait
probabilities and the age distribution. The checker evolves both
density matrices directly with the native amplitudes for ages 1–201.
It also checks individual ordered wait records on the simulator.
Both signs agree to $10^{-12}$. The formula holds for every positive
integer age under these conditions. A constant phase advance for this
comparison leaves open the effect of [intervening turns](SELF_START.md)
on less restricted paths.

## Comparison specified for the conditional draws

Check the exact calculation against an independent sample of the
local detector. Condition on the launch tag and the age of the first
successful 0–6 load comparison after launch, retaining the holding
setting. Never select on the final reading. Use the double leaving 0
for 6 with the vacancy at 13. Sample $2^{19}$ independent records at
each age 1, 25, 50, 75 and 101, seed 21122030 in age order. Use the
same sampled wait counts for the coherent and erased arms and separate
detector draws. Compare each count to its calculated probability in
units of its own binomial standard error. Report every bin. A departure
by more than five standard errors would trigger an audit. This simulation
checks the response conditional on age. It cannot measure the probability
of reaching that age.

The sampler draws the total wait count from the two negative binomial
laws with success probabilities $p_0,p_1$, mixed with weights $a,1-a$.
Their sum is the marginal count distribution because the readiness
effects are diagonal up to the final turn. The conditional evolution
retains the whole ray. Wait and ready filters commute during this
interval. For each count the sampler runs the last comparison and
the next detector on the executable. Averaging opposite relative signs
before the last comparison implements erasure. Neither sampling step
uses the predicted cosine.

| Age on 6 | Scored hold per opening | Predicted ready | Ready counts | Erased counts |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.002895 | 0.829064 | 434,930 | 437,957 |
| 25 | 0.00005251 | 0.835415 | 438,231 | 438,003 |
| 50 | $8.06\times10^{-7}$ | 0.840890 | 441,271 | 438,427 |
| 75 | $1.24\times10^{-8}$ | 0.835588 | 438,109 | 437,820 |
| 101 | $1.61\times10^{-10}$ | 0.830903 | 435,905 | 437,884 |

Erasure predicts 0.835464 throughout. All ten readings lie within
1.52 individual standard errors. Near a quarter and three quarters of
a cycle the detector does not resolve the arms. At age 101 the surviving
contrast factor $\eta^{101}$ is about 0.709. The unconditional difference
in scored readiness at this age is only about $-7.33\times10^{-13}$
per opening. These draws simulate selected local records. They do
not constitute a billion-opening free run or a laboratory observation.

## 2b · Which comparisons establish a particle clock?

Both homes can match launch and stay using their shared records.
The duration in this test is entirely on the clock at 6. They can
also compare the work with the separately prepared [pair](PAIR_ENERGY.md).
The [tick and phase lemma](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L242)
allows equal numbers of ticks to carry different phase advances. The
amplitudes and the sum over waits above are the extra premises for
this prediction.

**Control with no load deviations.** Start every home single with
reserve 3 and blank edges. Prepare the ground ray at 6 and $e_4$
elsewhere. Take an initial quiet turn at the first shared question
of 0 and 6, first for both, choosing the orientation that puts $U$
on 6. Now any of its three neighbours can turn this hand. Each stays
in D. The first successful load turn has probability $3h$ per tick.
Retain 0–6 with the inverse setting, one of six possibilities. This
gives precisely the same $P_n$ because the local filters and the two
turns at 6 are identical. The yield at 101 is about
$4.2\times10^{-30}$ per opening. There is no signed transport here.

**OW-03 is partial.** The transfer initiates a measurable oscillation
from a sharp input without a drive. The matched free intervals give
a fixed phase step and a decaying contrast. The measured release per
sign agrees numerically with the internal score gap. The same curve
with no sign, the chosen phase conversion and the [additional port
turn](SELF_START.md) prevent an inference to a universal frequency set
by independently determined inertial mass. For OW-02 and OW-30,
[recoil and wavelength](../../../candidate_laws/REQUIREMENTS.md#ports-current-and-matter)
still need an independent calibration on this carrier.

**Forecast ⚠️, with a material risk of 🚧.** The signed excitation
persists and the ordinary free transfer generates the beat. The phase
coefficient and the energy gap are declared. The [M5 clock](https://github.com/openwave-labs/openwave/blob/944d755a9b2a38468f153804d21141eee404ecfe/MODELS.md#L166)
received partial credit with a supplied quantity. The [M8 assessment](https://github.com/openwave-labs/openwave/blob/944d755a9b2a38468f153804d21141eee404ecfe/MODELS.md#L435)
illustrates why a phase advance alone can earn none. An independent
local review favours partial credit for the turn that starts a clock
on an identified carrier. The quiet control leaves a stationary
internal transition as an explanation. Only the maintainers can
grade the evidence.

Run from the repository root

```sh
python -m model.candidate_laws.duet.openwave.cycle
python -m model.candidate_laws.duet.openwave.cycle_sample
```
