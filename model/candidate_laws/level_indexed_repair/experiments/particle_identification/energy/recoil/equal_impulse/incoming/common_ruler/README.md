# Ranging both velocity chords on one target flight

On each of three complete Level 202 preparations, the same funded target entered from 1922 and passed 2038. It then crossed a second timed interval, on an arm chosen by the driver or the driver-free guide. Copies of that actual flight supplied a common return-work ruler for its four endpoints. **The incoming and outgoing displacement chords meet at about 90° even on the driver-free arm.** This establishes a change of mean direction on this ruler without assigning that turn to the driver's impulse. [Target identity, pilot timing and capture](../README.md)

## 2a, 2b · Paid survey at the four timing endpoints

The acquisition matches every original local book at the closing scientific gate. Give 384 grants in turn to each endpoint on a fresh copy. Allow the enrolled interior to pay to clearance and hold every outside payee. Subtract a separately cleared no-grant copy. In the compact survey the interior follows the two science routes and the target's connecting passage. The wider survey adds the two reference paths used on the shot. A commissioning copy gives four grants to **each** interior station, buys exactly one full three-door turn and matches every payout to its neighbour's receipt. The two apertures are alternative instruments with different boundary conditions. [Commissioning, blank and four funded books on each aperture](books.json.gz)

| Driver and outgoing endpoints | Interior stations, compact / wide | Incoming length, compact / wide | Outgoing length, compact / wide | Angle, compact / wide |
| --- | --- | --- | --- | --- |
| None, 2013→1605 | 36 / 46 | 0.910014 / 0.992594 | 0.911443 / 0.982927 | 90.02998° / 90.02549° |
| 1835, 1915→1813 | 34 / 44 | 0.910014 / 0.992594 | 0.910014 / 0.981602 | 90.00000° / 90.00000° |
| 1875, 1979→1709 | 36 / 46 | 0.910014 / 0.992594 | 0.910014 / 0.982044 | 90.00000° / 90.05102° |

Lengths use the square root of the reciprocal return-work response. If $H_{ij}$ is the excess issue count at $i$ for a deposit at $j$, divided by $3\cdot384$, set $D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}$. Call the two ordered chords $AB$ and $CD$. Their squared lengths are $D_{AB},D_{CD}$, and twice their scalar product is $D_{AD}+D_{BC}-D_{AC}-D_{BD}$. The six measured squared distances on each aperture give a positive-definite three-dimensional Gram matrix on these four points. This verifies the Euclidean chord construction for that survey.

The independent checker also solves the grounded three-door Laplacian exactly over rational numbers. Its inverse is the large-dose Green response. For each of the four 384-grant sources, the measured incomplete door turns and final holdings account *exactly* for the difference from the Green column at every endpoint. The certified Green angles lie between 90.00011° and 90.05551° across the six apertures. The observed finite-dose range is 90° to 90.05103°. On each arm the aperture changes absolute lengths materially. [Rational reconstruction and finite-dose correction](read.py)

## What this bounds

Assign positive durations to the two timed passages in one common frame and interpret each chord divided by its duration as the target's mean velocity. Write $s,t$ for the two speed magnitudes, $\theta$ for the measured chord angle. Then

\[
\frac{|\Delta v|^2}{[(s+t)/2]^2}
=2(1-\cos\theta)+2(1+\cos\theta)\left(\frac{s-t}{s+t}\right)^2.
\]

All six measured scalar products are nonpositive in exact arithmetic. Thus **the magnitude of the change is at least $\sqrt{2}$ times the arithmetic mean of the two positive speeds** on each surveyed flight. Equal before/after speed magnitudes attain the angle-dependent minimum. No assignment of seconds to a receipt or equal speed of two pilots enters the bound.

This compares finite-interval displacements on one stationary four-point ruler per preparation. It does not calibrate a three-dimensional inertial frame common to the three instruments, prove straight free coasting within either interval, or determine the total physical momentum supplied by the driver and guide. The bent driver-free route satisfies the same bound. A [midpoint survey of each individual leg](straightness/README.md) resolves a bend even within each timed interval. [Independent guide response during the collision](../../support/during/README.md)

Run `python3 -IBS read.py` for the standard-library verifier and `python3 -IB acquire.py` for the native acquisition.
