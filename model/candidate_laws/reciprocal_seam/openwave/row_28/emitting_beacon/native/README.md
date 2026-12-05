# A Level 1 emitting beacon with three independent clock records

**A signed beacon can supply the held four-epoch period comparison.**
On a complete settled Level 1 sphere, a source-only controller launches
four pairs of marked pulses. A near detector uses its own signed
seam readings and a previously frozen impulse response to recover
each pair. A second detector farther away independently recovers
the same pairs. Three separately sampled hands date the source
marks and both sets of arrivals. Nothing reflects the pulse.

This is a timed **commissioned signal** on the active flux-enabled law.
The hands read booked exposure, not proper seconds. The experiment
does not establish an optical eikonal, free comoving motion, or
expansion. Its decisive result is that the same four near-detector
periods, on equally spaced observation starts, can come from either
a source change or a near clock change. Both are detected by
independent observer comparisons.
[Raw records and three clock banks](clocked-train.json)

## What the named observers read

- The input is the complete 80-observer Level 1 release
  `20261203-electric-seams-v1`, manifest SHA-256
  `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
  The code checks four archived material files against that manifest.
  The complete enrolled face component at the designated source has
  seventeen faces and 75 seams. Both ends of each seam agree on its
  enrolled slots and the sign of its archived primary electric change.
  Matched fresh replicas retain that wiring but supply a separate
  balanced source preparation.
- Observer 2 reads seam 2→5 just before and after each closed winding
  on (2, 5, 21, 62, 24). Each winding restores the stock and writes a
  signed field mark. Four pairs use the signs `(+,-), (+,+), (-,+), (-,-)`.
  One whole turn of the local drive counter separates the two marks
  in each window. The drive calibration and the independent observing
  hand are different instruments. Gating two marks in each window
  does not create an autonomous or continuous optical carrier.
- Observer 4 reads seam 4→8. An independently calibrated single
  pulse freezes the near decoder before the two spoof arms. Observer
  10 reads seam 10→13, selected from the wiring before looking at
  the field. The signed observer recurrence predicts that tap
  without fitting it. Subtract the matched blank and successively
  subtract tails of already recovered pulses. The signed residual
  at the first nonzero response yields the next mark's sign without
  reading the source schedule. On this chart all 48 detected marks
  match the source, at offsets two and four booked field samples.
  Exact rational field recurrences independently reproduce all 426
  active-trial signed seam contrasts and both polarities of the
  calibration at both sites. The readout does not assume a range
  or infer a delay from a pulse envelope.

Independent spectral hands have distinct local phase origins. Each
uses the two previously characterized port gaps, a fresh quadrature
count bank of 2,097,152 shots per setting, and the declared unaliased
branch. Absolute phase zeros never enter a period. For the nine
arm–observer banks, the binomial union bound gives simultaneous
99% coverage under the stipulated independent-count model.
Every observed gap between successive window starts contains 3.2
booked exposure units, even in the near-clock duty control.
The fourth window is absent from the drift extrapolator.

## Same near periods, two experimentally distinguishable causes

These are the exact programmed periods. The measured intervals from
the three independent hands contain the numbers shown.

| Arm | Emitting hand | Near receiver | Far receiver |
| --- | --- | --- | --- |
| Ordinary stable train | 0.8, 0.8, 0.8, 0.8 | 0.8, 0.8, 0.8, 0.8 | 0.8, 0.8, 0.8, 0.8 |
| Deliberately chirped source | 0.8, 1.0, 1.4, 2.2 | 0.8, 1.0, 1.4, 2.2 | 0.8, 1.0, 1.4, 2.2 |
| Near-clock duty only | 0.8, 0.8, 0.8, 0.8 | 0.8, 1.0, 1.4, 2.2 | 0.8, 0.8, 0.8, 0.8 |

Each spoof has positive period increments in a geometric progression.
Using only its first three measured near periods, the source-chirp arm
predicts a fourth period in [2.053775, 2.384811] and reads
[2.190022, 2.209222]. The near-clock-only arm predicts
[2.054016, 2.383572] and reads [2.191222, 2.210397]. Its full signed
trace is identical to the ordinary arm at **both** receivers.
We increase the near clock's duty only during its pair, then
compensate outside the marked interval. This preserves the starts'
spacing. The equality is of near measured period targets, not of
all possible local records.

The independent emitting hand rejects stability in the chirp arm.
Comparing the **same marks** cancels that fake shift. All four
near/emitted frequency quotients contain one. In the near-duty arm
the emitter really is steady in its own recorded units, but the
measured fourth near/emitted quotient is [0.357357, 0.369227].
The independent farther witness remains steady and exposes the
clock intervention. Three initial readings plus a correct
held fourth, or stable emission alone, would not suffice.

This negative control falsifies interpreting the numerical period
pattern alone as expansion. The paired-mark periods are discrete
observables on the booked apparatus, not independently established
instantaneous optical frequencies of the de Sitter theorem.
Using that theorem needs an independent proper-clock mapping,
emitting-line and received-ray identification, and the freely
comoving branch. The field run never imposes those geometric
premises and performs no fit to a desired rate.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.native.clocked_train --verify
```
