# Can the pulse set the interior mark?

[Two complementary visits](../../../../../../../horizon_response/normalization/pulse/pair/README.md) restore the joint signs when the field stays parked between them. A fresh field gives the same return rate and a different correlation.

**A receiver can use its measured phase to set the next colour
comparison.** Every resolved batch gives a maximal one-direction
step and an independent hand reading on the retained pairs. No
measurement is discarded. A direct coupling on individual c5 trials
also gives one-direction loss. Even when adjusted to give exactly
the sign and survival rate at B, that coupling leaves a measurable
shortfall on the hand.

[Replay](read.py) · [Rates](record.json) · [Independent checks](test_step.py) ·
[Eight tracks](../../../../../../../horizon_response/normalization/INCIDENCE.md)

The contacts and pulse come from Level 202 run `level202-r3000`,
release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The measurements below are simulated follow-ups, including the
calibrated frames, repeated copies, disclosure, continuous exposure
control and parking. Keep separate the arrival at the receiver and
the later communication of its measurement to observer 0.

## One measured command held across a batch

Take all the weak arrivals and misses in the
[three terminal preparations](../scale/README.md) after free flight.
The reading at each end gives a signed motion phase φ and a
calibration phase k. At Near and Far the shifts φ/k are −1/27 and
+1/243 in charge thirds. Near's count is 2 and Far's is 3.
Neither count enters the exposure command.

On the [enrolled pair](../../../../../README.md) use a = 1597151118,
b = 1597151106, probe j = 1597150785 and hand 1597151113. Prepare
the balanced pair O. Hold the disclosed command h fixed for every
copy in that batch. Set the partner frame once to protect positive X.
Exchange b with j through h, then read j. Only this last binary
reading labels retained and rejected pairs. A failed phase calibration
parks the exchange and remains in the report.

On the negative X branch the amplitude to retain the probe order
is (1 + exp(−ih))/2. Put R = sin²(h/2). A fraction R/2 of the
whole batch is lost, entirely on negative X. The remaining report
and [first hand](../../../../../../README.md#2-how-fast-do-two-hands-separate)
give

    forward = 1 − R/2,       x = R/(2−R)
    reverse = (1−R)/forward
    hand² = 1−x² = reverse/forward.

The programme reads the first Y response after opposite shifts on
separate retained copies. No survival fraction goes to the hand.
An opposite visit at the same h returns the home signs to O.
The odd comparison on the two losses of this reversal is (R/2)².
Continuing instead through π in the original frame reaches D.
Both losses are on the same line and the combined odd rate is zero.

* With h = |φ| the measured phases give x about 9.4084 × 10⁻⁷ and
  1.1615 × 10⁻⁸. The predicted deficits 1 − hand² are respectively
  8.85 × 10⁻¹³ and 1.35 × 10⁻¹⁶. These small deficits use the
  exact expression x². The numerical hand check resolves only about
  10⁻¹² in its square.
* For a visible mark choose a gain G = 243π/2 per charge third and
  set h = G|φ/k|. This supplied gain places the predicted Far response
  at a half exchange. Near then gets 9π/2. Both give x = 1/3,
  forward 3/4, reverse 2/3 and hand² = 8/9 at exact input.
  The [phase errors](../scale/README.md#resolution-and-failures)
  allow up to 0.000049 radians in h. A matched blank with true zero
  motion loses at most 2.69 × 10⁻¹⁰ of a batch at those errors.
  Halving the gain gives x about 0.07901 at both appointments.

Every batch uses its own measured h without selecting favourable
commands. These are predictions conditional on a recorded setting.
The choice to drive a later comparison with that setting is visible
in the gain control.

## Direct coupling to the freely arriving field

Instead of computing a command, take the balanced pair and swap b
into the j slot on the [terminal route](../../README.md). Both
stocks carry +1. The probe becomes the spectator. Associate positive
and negative X at home with A and R at the test link. Expose the
colour and lower weak orders to the same T splitter and recombine
after the electric phase. The retained order returns b by the
inverse route. A weak arrival is the sole rejection.

With splitter angle t put η = sin² t. Up to a common phase the
negative X amplitude is 1−η+η exp(iψ), with ψ = 2E/27 plus a chosen
quadrature phase. The positive X amplitude stays one. For
z = ⟨exp(iψ)⟩ the retained pair in the two correlated orders has
unnormalized matrix

    [[1, m*], [m, S]] / 2
    m = 1−η+ηz,        S = 1−2η(1−η)(1−Re z).

Thus x = (1−S)/(1+S) and survival is (1+S)/2. The hand can still
align the measured phase of m and read the first Y difference. Its
square is 4|m|²/(1+S)². The deficit from the pure-pair prediction
is **4η²(1−|z|²)/(1+S)²**. Separate Gaussian quadrature checks the
matrix calculation on the [c5 ground](../README.md).

For a direct comparison with B use a quarter turn in the clock
owner's outward convention. Calibrate η on separate matched live
frequencies to set S = 1/2. This deliberately adjusts the sign and
survival targets. The two remaining tests are the blank and the hand.

| Receiver | η | Live loss | Blank loss | Live hand² |
|---|---:|---:|---:|---:|
| Near | 0.473993 | 0.25 | 0.249324 | 0.879982 |
| Far | 0.491321 | 0.25 | 0.249925 | 0.879198 |

For the unturned half splitter the live and blank losses are both
about 0.0028. Merely tuning a sign fails to reproduce the independent
pure-pair hand.

### Why an exact pure maximal step would lose sensitivity

On the [local field history](../../../first/README.md) through
either first arrival, the two preparations have the same support.
Each is faithful there after fixing the common central readings.
This remains true for any finite product of matched trials.
Suppose a fixed instrument followed by disclosure of just the final
retain bit gives a pure retained pair on live trials. The probability
to retain and find any orthogonal pair is zero. The corresponding
positive effect therefore also vanishes on the blank. The two
retained pairs must have the same ray if nonzero.

At maximal retention the protected positive X branch is never lost.
Its rejection is another zero effect and so it is never lost on
the blank either. This fixes the normalization of the retained ray
on the blank, since the partner intervention leaves the unconditional
home distribution unchanged. The original binary response must then
be identical. This argument assumes identical ancillary inputs and
no separate information about which launch occurred. The first
experiment keeps the whole command as an additional observed record.

## What if the command changes on every pair?

As a separate control take N independent electric samples per arm
on matched copies and drive the exchange by the **signed** G times
the difference of their means. Pool all retained pairs without
their command labels. For a common Gaussian variance σ² per sample
use the matrix above with η = 1/2 and
z = exp(−G²σ²/N − iGd) for shift d. The live survival is exactly
3/4 at either appointment. With N = 2³², blank losses are about
0.000035 and the live hand² deficits about 0.000125. The chance of
a single mean command differing from its ideal by over 0.075 radians
is below 0.0001 at either receiver. With one sample per arm, both
blank and live give 1/4 loss and hand² = 4/9 to displayed precision.
These calculations use a supplied direct electric meter. No such
sample banks were acquired.

The controlled step establishes one correspondence between a measured
pulse and a subsequent conditional colour report. The gain, command
transmission and booking times remain apparatus choices. Identifying
the tracks as prompt physical paths and the hand as a proper-time
ratio requires separate evidence.

From RER run the following after verifying the [input rates](../scale/README.md).

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.transfer.ground.step
python3 -B -m "$p.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/ray/transfer/ground/step
~~~
