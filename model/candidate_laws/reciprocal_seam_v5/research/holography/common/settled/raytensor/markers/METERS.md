# Do the two quarter turns take the same time?

D and B compare the phase of the prepared signal. H and Y time
the same two procedures on separate matched copies. The signal
gives the same phase advance and the same accumulated exchange
action in both. The charge advances by a factor between 1.98
and 2.02. These measurements separate a clock reading from the
action of a particular sequence of exchanges.

[Plan and opening](PLAN.md) · [Reader](meters.py) · [Sign and charge counts](meters.json) · [Independent checks](test_meters.py)

## Three readings on the same pair of intervals

Start at the successful preparation and finish after the two
selected exposures or one complete free list. The [preparation
proof](PROOF.md) specifies the four and seven contacts respectively.

* **Signal.** For a pilot (s+X)/√2 compare the calibrated
  returns to that pilot and to (s−iX)/√2. Twice the return
  minus one gives the cosine and sine of the lag. Take the
  angle of this pair. Repeat with Y in place of X. These X,Y
  are the two columns in the proof. The pilot counts are in
  the [receiver trials](measurements.json).
* **Exchange.** Just before each contact use fresh copies and
  helpers 1600534783 and 1600534770 supplied in label 3.
  Run the difference test on the two seats. Returning both
  helpers to 3 has probability one quarter of the odd weight,
  since the accepted operator is i(I−S)/4. Sum four times
  these rates over all visits. The [path check](test_meters.py)
  expands every swap choice on every input pair. Disjoint
  contacts commute, so either can be tested first.
* **Charge.** Prepare H and Y at 1600534556 and 1600534559 in
  labels 1 and 4, with TH and HY fields −2 and 0. Keep TH
  exchange off. Pulse HY once before and once after the
  interval. Ask if Y has the positive charge. On each branch
  the source contributes the same electric price and its
  exchanges leave TH and HY unchanged. Thus the
  [two-pulse formula](https://github.com/FloatingPragma/observer-patch-holography/blob/e772fbe7f17d42aeabdbb4a2db0d209e2b146546/model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/raytensor/diamonds/DURATION.md#a-phase-from-the-terminal-answers)
  applies. Use the single-pulse frequency for the contrast,
  subtract the phase of the zero hold and check a copy of the
  charge between pulses. Copying removes the interference term.
  The short positive branch is fixed by the prepared fields
  and range of holds. A terminal charge reading alone leaves
  the sign and winding ambiguous.

| Reading | Two exposures | One free list |
|---|---:|---:|
| Pilot lag, radians, both pilots | [1.5693, 1.5721] | [1.5694, 1.5722] |
| Sum of odd weights, either active input | [0.9993, 1.0008] | [0.9993, 1.0008] |
| Sum of odd weights, either pilot | [0.4998, 0.5002] | [0.4998, 0.5002] |
| Sum of odd weights, blank | [0, 0.00000013] | [0, 0.00000022] |
| Charge advance, radians, all five inputs | [0.01843, 0.01861] | [0.03695, 0.03713] |

## Can extra revolutions hide a common rate?

Write b and f for the measured charge advances and B and F for
the corresponding pilot lags. Assume a constant w turns the
charge advances into pilot lags modulo 2π from the same start.
Then w(f−2b) equals F−2B modulo 2π. In the exact calculation
b = 2/108, f = 4/108 and B = F = π/2. The left side vanishes,
the right side is a quarter turn from zero. Even reversing the
sign of either pilot lag leaves this distance unchanged.

With the counts alone let e and h be the largest deviations of
B and F from π/2 in their intervals. The circular distance on
the right is at least π/2−2e−h. Divide by the largest possible
absolute value of f−2b for the **same pilot**. On both pilots
the magnitude of any such rate must exceed 18,000 radians per
charge radian. Finite counts leave high windings open. This test
uses the calibrated branch of the charge comparison throughout.
The exclusion concerns one rate across the two programmes.
The source is driven differently in the two intervals.

## What happens to a supplied population ratio?

Choose blank, sum and difference with probabilities 1/2, 1/4
and 1/4. The input ratios to blank are both 1/2, as in the
[thermal comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/e772fbe7f17d42aeabdbb4a2db0d209e2b146546/model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/raytensor/diamonds/THERMAL.md). If each failed
attempt draws another independent input, accepted weights are
proportional to 56, 3 and 4. The [measured acceptance rates](measurements.json)
give active to blank ratios in [0.05354, 0.05359] and
[0.07140, 0.07146], enclosing 3/56 and 1/14. For equal
exchange actions these unequal ratios preclude a single
Gibbs temperature on the three levels for this mixture.

If the sender instead retries the same chosen input to success,
the delivered ratios return to 1/2 by construction. The mean
cost per delivery is 256/7 + 512/3 + 128 attempts, with count
bounds [335.16, 335.34]. These attempts occur outside the
timed interval. The ratios in the second procedure come from
input selection. A thermal interpretation needs independent
equilibration evidence.

## Uncertainty of the grouped trials

For each question draw a multinomial count from the simulated
branch probabilities. Each bin has a binomial marginal. The
[receiver](reader.py) uses a radius √(32/N) on each square root
frequency, squares the nonnegative endpoints and adds 10⁻¹⁰
outward in probability. For a Bernoulli frequency q and mean p,
the relative entropy is at least (√q−√p)² by the logarithm
inequality applied to the square roots of the two likelihood
ratios. Thus each tail is bounded by exp(−32) by the binomial
Chernoff bound. The two receipts use fewer than 20,000 such
frequencies, giving a joint exception at most 40,000 exp(−32)
under the grouped sampling law. No independence across questions
is needed for that bound.

Use 2⁴⁰ attempts per receiver question, 2⁴² per sign and 2⁴⁶
per charge question. Failed launches remain in each denominator.
Divide joint intervals by the acceptance intervals only after
bounding the raw frequencies. The probability allowance covers
the 2⁻³⁴ rounding grid for cumulative bins and the comparison
tolerance between the two replay implementations. Agreement
between programs is a numerical check. Systematic errors in
the preparation model or calibration lie outside these bounds.
