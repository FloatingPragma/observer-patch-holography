# Can a second receiver separate extra noise from a change in coupling?

**Yes, on these calibrated preparations.** In the same 64 records,
observer 25 sees a change from −0.083022 to −0.003049 radians as
observer 10 quadruples the pulse rate. A single gain predicts both.
Adding extra noise on high or low frequencies changes the interference
contrast and leaves the phase difference intact. An inserted 5% phase
change at the faster rate fails the prediction.

[Design](DESIGN.md) · [Detector records](records.json) · [Predictions](comparison.json) ·
[Derivation](PROOF.md) · [Lean identities](Recovery.lean) · [Independent arithmetic](check.py)

[Independent review](AUDIT.md)

## What was measured

This is a new calculation of simulated detector probabilities on the
complete Level 1 sphere, release `20261203-electric-seams-v1`, seed
2026120113. The [Collider acquisition](acquire.py) checks the run
manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`
and [catalogue](../../../runs/manifest.json) SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`
against the endpoint records and kernel. The [declared field, lift and
record schedule](../../../SPEC.md#declared-construction) are held fixed.
Only the first preparation uses the declared vacuum alone. The other
two add controlled radiation to it. None describes a new archived event.

* The 80 observers supply their 105 signed contact pairs. The
  [two-wait comparison](../../experiments/visibility_calibration/README.md)
  on **26 independent contacts** gives 26 single and 325 joint fringe
  sizes per wait, 702 settings per preparation. This reduction uses
  the supplied incidence and the known cycle space. Each fringe needs
  several preparations. The [decoder](read.py) uses no chart areas,
  frequencies, noise profile, sharp pulse readings or value of the gain.
* With the other contact fixed at its unchanged address, compare 10–11
  in its two positions and read the phase difference at 1–3 after
  two local records. The answer 0.0038314176 radians sets the one
  conversion for that preparation. Only this phase enters the forecast.
* At the writer, start in either position and exchange the two charges
  every eight or every two records. Each receiver compares its two
  alternatives at the same final age. The third address is read unchanged
  on both arms. At the receiver record the blank probability at phases
  0, +π/2 and −π/2. The two opposed settings and the zero setting
  give the imaginary and real parts of one interference signal. The
  [previous driven check](../released_kernel/README.md) was known. These
  are held settings for the decoder, with no claim of blind discovery.

| Writer → receiver | Cycles in 64 | Conditional phase in radians | Vacuum visibility | More high-frequency noise | More low-frequency noise |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 → 25 | 4 | −0.083021759 | 0.965465 | 0.930129 | 0.934123 |
| 10 → 25 | 16 | −0.003049210 | 0.965465 | 0.930129 | 0.934123 |
| 25 → 1 | 4 | +0.071466598 | 0.987458 | 0.974199 | 0.975949 |
| 25 → 1 | 16 | +0.009874275 | 0.987458 | 0.974199 | 0.975949 |

The two added noise profiles multiply the losses of different optical
lines by factors ranging from 1.265 to 2.868 and 1.132 to 2.735,
respectively. No single noise multiplier fits either profile. The
two-wait prediction gives the complex receiver readings within
5.56 × 10⁻⁸. All twelve held gain estimates agree with their respective
anchor within 1.83 × 10⁻⁷ relative. A separate calculation using
[held electric pulses](../released_kernel/records.json) places each of
the fifteen phase scales within 2.05 × 10⁻⁹ relative of 1/12, allowing
for storage rounding. This corresponds to 1/18 per electric third under
the supplied charge convention. It does not calibrate physical α.

Moving the receiver one record late changes every phase prediction
by over 0.005 radians. Using the other noise profile leaves the
phase ratios consistent but fails the complex readings by over
0.003. A tag destroying interference makes the gain unmeasurable.
The 5% mask change shows sensitivity to an extra source-dependent
phase. A controller that inserts such a phase could imitate a changed
coupling. None of these controls is evidence of intrinsic running.

## A check on the Collider catalogue

The [frequency comparison](https://ldc.floatingpragma.ai/catalogue.html#modes)
uses a **different** closed chart at Level 202, radius 3,000, seed
2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [coverage check](catalogue.py) reads the same modes, changed
openings and supports as the [catalogue reader](https://github.com/muellerberndt/large-defect-collider/blob/16c35a3dd25ef22c7edd4cc7291357670f6e371c/docs/LSS/reading-index.js#L870-L956).
Near and Far both miss lines 13 and 18. Under the joint opening change
at contacts 14 and 91, only one pair of the four listed channels covers
all 27 lines. Isolated at offsets 1597173337–1597173339 resolves line
13. Connected at 1597173384–1597173432 covers the other 26, including
line 18. Either alone can miss a change of preparation.

A new coherent experiment isolating those lines on that chart would
predict second-to-first **log loss** ratios 10/3 and 29/9, respectively,
under the hypotheses below. These are predictions for a proposed
instrument. The catalogue supplies sharp electric changes and a sample
convention. It supplies neither the required coherent writes and phase
readout nor a measured correspondence to these Level 1 clocks. The 27
lines count no particle species.

## What remains

For OW-23 the writer changes its drive frequency. The fixed-address
receiver can only see propagation and the common phase gain on this
domain. A response from a sector able to redistribute its charges,
selected independently of the apparatus, could behave differently.
The [active contact](../charge_radius/README.md) still needs that
identification and an onset tied to the lightest charged excitation.
The static and travelling responses here can calibrate detectors for
OW-20 and OW-29. Physical range, limiting speed and an absolute
unfitted strength need separate premises. No filing is requested.

## Replay

Run from the RER root with Python, NumPy, SciPy, Node and the adjacent
Collider checkout. Both acquisitions default to mounted manifests.
Use `--archive-only` for the checks against the bound local data without
the external drive. The reader and rational check run offline on the
committed records. Numerical comparisons allow floating-point variation.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.noise_control
python3 -B -m "$m.acquire"
python3 -B -m "$m.read"
python3 -B -m "$m.check"
python3 -B -m "$m.catalogue"
python3 -B -m unittest "$m.test_noise"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_23/noise_control/Recovery.lean)
```

The [raw bank](records.json) has SHA-256
`49f977fb1b02f1e4eeb165f61ed9c62080043cccbe2f9db97ce21278e5fba2bd`.
