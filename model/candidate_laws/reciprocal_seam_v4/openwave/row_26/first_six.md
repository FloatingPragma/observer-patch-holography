# Can the first six colour ranges detect the GH source?

**Both directions give zero change in the six-range combination for every GH lottery.** The receivers have sensitivity to the port convention. Reversing the booked turn on CD takes the combination from 0 to 4. The source contrast cannot yet have reached any of the six first receptions.

[Transmission test](test_first_six.py) · [Signed range geometry](pair_flat.md) · [Two-radius comparison](rim_shift.md) · [A later contact clock](../row_27/visit_clock.md)

## 2a · What A, B, C and D record

Use the [registered contacts](seven_registration.json) for A 1549354427, B 1549354425, C 1549354378 and D 1549354381 on the [nine-holder release](nine_markers.md). Level 202 run `level202-r3000`, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This is a simulated follow-up. All nine have colour charge +1 in thirds, with exterior sum nine at H. Each sender starts immediately before its first contact toward the receiver. Use fresh trials for each ordered pair. Prepare the sender in a uniformly sampled one of the twelve positive colour rays P. Other sites are independently uniform except that G,H receive the [invariant exchange lottery](relay_entropy.md) at launch. Its two individual marginals are uniform at every setting. Keep it independent of the sender.

For the alphabetically forward transmission the team A,C,E,F,G applies the [booked turns](../../charts.py) on its ends. For the reverse transmission the team B,D,H,I does so. For the port projector p on the team's end, use the colour turn exp[iθ(p−p*)], where * denotes entrywise conjugation. Turn before each exchange and undo it afterwards. Use θ = 2πj/12 with the same j throughout a trial. At the first possible receipt test P against P* and assign 0 to the remainder. Keep all outcomes.

Divide the twelve mean signs by the one at θ=0, giving y. Each advancing exchange with a fresh uniform partner halves the contrast and rotates it by the booked turn or its inverse. A side exchange on which the signal stays halves the contrast without rotating it. This follows by tracing out the other party in (I+i Swap)/(1+i). The twelve signed colour axes have isotropic second moment. Thus y equals one third of the trace of the product of advancing rotations. It has Fourier degree at most three. Measure the squared range as −3y″(0)/2, or three times the sum of n² times the real Fourier coefficient for n=1,2,3. This calibration gives one on a single step. The test uses the two-site evolution before comparing with the following values.

| Pair | AB | AC | AD | BC | BD | CD |
|---|---:|---:|---:|---:|---:|---:|
| Forward reception cut | 3 | 6 | 7 | 1 | 2 | 2 |
| Reverse reception cut | 3 | 3 | 8 | 1 | 6 | 2 |
| Squared range, q=1/√5 | 1 | 2+2q | 5+4q | 1 | 2+2q | 1 |

Cuts are indices on a repeating five-layer programme starting with BC and GI at zero, not travel durations. The sign at zero is at least 1/16. At absolute error ε on each raw mean, the normalized mean error is at most 2ε/(1/16−ε). At ε=0.00001 the resulting bound on the six-term sum is below .081. This specifies a sufficient resolution, without assuming sampling precision.

## Why the response vanishes

Trace each receiving effect back through its earlier contacts. None includes H at launch. For instance A reaches D through AB at two, BC at five and CD at six. D can meet G at three, but GH at four cannot send anything back to D before DG at eight. Removing H therefore leaves exactly the independent uniform bystanders required for each first passage. The argument covers any GH alternatives with the same G marginal under these fixed settings. It does not require the contrast to be small.

With D the squared range matrix and c=(1,−1,−1,1,0) in ABCDF order, the [combination controlling the first scalar variation](pair_flat.md) is

    L = −cᵀ D c / 2 = AB + AC − AD − BC + BD + CD = 0.

Reversing the CD service alone changes BD to 2−2q and AD to 1. The measured L becomes 4. This is an apparatus control, not a GH variation. The sign reports measure the calibrated transmission independently of the predicted station coordinates, but the directional information enters through the booked operations.

**2b · Limit.** With a common launch at cut 1 the first individual reports whose causal past includes both source holders are D at 9, C at 12, B at 16 and A at 18. These are opportunities, not guaranteed detections. A delayed comparison can involve multiple paths. The first-passage formula does not calibrate it. This test leaves open a physical ruler, waits and the area inferred by such a ruler. The colour bystanders here differ from the common background of the [charged marker trial](spot_metric.md).

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_first_six"
~~~
