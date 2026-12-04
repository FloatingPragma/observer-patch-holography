# Two seam readings recover a repeatable line on Level 202

**The same centre reading can conceal two different launches.** On the
radius-7,904 Level 202 camera, the respective outer-face loops give the
same centre scalar at every free update. A receiver that retains two
signed seam increments tells them apart and reads the same temporal
line with opposite sign. It predicted all **144** held individual seam
increments for four new arms, and its records recover the repeated source
sequence without reading the booking plan. This is a finite field
instrument, not yet a sky bearing or an astronomical wavelength.

## What was prepared and read

The rank-49 wiring certificate and the current
`20261203-electric-seams-v1` manifest are checked against SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
We retain the enrolled wiring of the original camera but open just the
three previously surveyed faces of the work aperture. One charge is
booked to a chosen outer face, goes around its rim, and retraces its
approach. Both arms restore all stocks and preserve every charge before
the reversible free-field step. The two-loop arms use **the same stock
in sequence**, not two autonomous emitters. This is a commissioned
source and spectator detector on the same law. No new large slice was run.
[Work-aperture wiring](../../row_30/collective-wiring.json)
· [Calibration and held sequence](DESIGN.md)

The centre's two receivers orient their readings along its two shared
seams. Its first exclusive seam is the scalar control. At each booked
update, record the signed electric values immediately before and after
the step and subtract the difference of a matched parked preparation.
The parked arm starts from the same reference and need not be field-free.
At the source, read the flux change on a private rim during its booking,
separately from the receiver. The receipt retains both readings at both
ends of these comparisons and the actual addresses. [Full receipt](native-line.json)

| Source arm | First two shared seam increments relative to parked | First scalar increment on the exclusive seam |
| --- | ---: | ---: |
| Calibration left | \(7/3,\ 1/3\) | \(1/3\) |
| Held right | \(1/3,\ 7/3\) | \(1/3\) |
| Held equal pair | \(8/3,\ 8/3\) | \(2/3\) |
| Held opposite pair | \(2,\ -2\) | \(0\) |
| Parked | \(0,\ 0\) | \(0\) |

## Why it happens, and what was held out

The signed enrolled rims give the face matrix
\(K=\begin{pmatrix}6&-1&0\\-1&6&-1\\0&-1&6\end{pmatrix}\).
Reflection interchanges its outer faces and preserves the scalar detector.
In the free flux equation the face readings obey
\(B_{n+2}=(2I-h^2K)B_{n+1}-B_n\).
The **difference of the two shared-seam readings** is proportional to
\(B_{\rm right}-B_{\rm left}\). It selects the odd mode of \(K\), with
eigenvalue 6. The first three measured odd readings,
\(2,8/3,14/9\), independently determine the multiplier \(4/3\).
The cadence line therefore has \(\cos\theta=2/3\), or 0.841068670568
radians **per booked field update**. The next left reading is
\(-16/27\), the held right trace has the opposite sign, the opposite
pair doubles it, and an equal pair cancels it while remaining visible
on the scalar channel. A cancelled channel supplies no frequency.

We froze predicted arrays before running the held right, equal pair,
opposite pair, and repeated-sequence arms. An independent rational
recurrence predicts all three centre seams, and the calibrated odd
sequence predicts their difference. After each update, the first
response to a new write of weights \(a,b\), after subtracting previous
responses, is \(((7a+b)/3,(a+7b)/3)\). Inverting this measured
two-channel map recovers the source marks at updates 1, 3, 6 and 9
exactly. The unchanged centre scalar alone cannot provide that
inference. This is an example of structure recovered by specifying
which signed comparisons an observer retains.

## What would make it an optical measurement?

The two-seam sign identifies **which enrolled outer face** was driven.
It is not an independent direction in the receiver's sky. The
oscillation gives a **line against a field cadence**, not an emitted
rest wavelength or a line timed by an independent receiver clock. The
native rank-49 birth and work receiver do not have matched terminal
hands for the same signal. [Recorded endpoint clocks](../../row_27/FIELD_CLOCK_ENDPOINTS.md)

The finite [phase comparison](PhaseLine.lean) states what would suffice.
Matching the **same unwrapped phase advance** on independently
calibrated source and receiver clocks makes the frequency ratio the
inverse elapsed-time ratio. Two wrapped phase trains alone can be
identical despite unequal physical intervals and frequencies. A
sufficient bearing experiment additionally records the same signal
against two independent calibrated baselines in the receiver's frame.
Keep that reader's spectral and directional outcomes linked to the
same emitter tag, then forecast a fresh source pairing. A larger
first-receipt archive does not supply these missing measurements.

This is progress on the detector premise for the Layer 2 survey
comparison. It does not predict a BAO feature or change the OpenWave
Maxwell/photon score. A telescope comparison additionally needs an
identified population and its excess of angular and wavelength pairs
over the survey background.

## Verify

From the RER checkout:

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.layer2_receiver.native_line "$archive" --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_29/layer2_receiver/PhaseLine.lean)
~~~
