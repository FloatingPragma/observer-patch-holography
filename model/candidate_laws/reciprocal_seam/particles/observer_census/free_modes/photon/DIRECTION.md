# Which field does the travelling charge excite?

**The released packet selects the electromagnetic direction on the declared five-level code.** At comparison 13 the receiving station's unit reference reads +0.44751 radians. A neutral weak probe gives zero. Together they predict −0.44751 radians for the other weak probe. The held reading agrees. A second receiver test combines the two charged routes and checks for a return to the calibrated radiation vacuum. Its results give a separate bound on one quantum.

These are simulated measurements on a fresh replica of the [Level 202 charged circuit](QUANTUM.md). The registered charges enter the detector. The identification of their relative phase direction holds within the neutral plane of the paper. A scalar oscillator with these same couplings remains compatible. Two transverse responses at one physical momentum and a common limiting speed remain open.

[Design and follow-up](DIRECTION_DESIGN.md) · [Signed readings](direction.json) · [Vacuum coincidences](capture.json) · [Independent recurrence](verify_direction.py)

## One source, one receiver, three tests

The sender at 1557806150 completes the face 67 circuit and parks. The receiver at 1557806168 and its five neighbours on face 75 share no station with that circuit or its balancing charges. They use the same 13 free comparisons as the earlier cosine detector, counted from release on the declared c3 schedule. This tests one packet, a fixed superposition of modes. There is no identification of comparison count with physical distance or elapsed laboratory time.

Keep the chart, the strict source result at rank 49, the declared electric step and the parked arm. The receiver places the three colour labels, the upper and lower weak labels and a vacancy in order around its rim. Their total charge vanishes. A common reference flux, the running sum of those charges, supplies exactly the required outward divergence. Matched subtraction removes this reference. On all six seams through comparison 13, the Collider and the native camera without the added meter agree exactly on the change due to the sender.

To read one label, bring it and the vacancy to adjacent slots by full exchanges. Carry the label around the rim, perform four cleanup exchanges and undo the staging. Each step uses the [registered exchange](../../../../electric.py). The complete operation restores each label and shifts every oriented rim reading by the same integer n. The receiver compares that operation against doing nothing in a supplied coherent interferometer. All exchanges in this terminal instrument occur before the next free field update, as in the camera launch. A new schedule would require a new calibration. The recorded probabilities use the parked phase origin, erasure of intermediate route records and the same supplied c4 and c5 as the source test.

Combine the three colour windings in sequence on one arm. Each of the six permutations returns the original label order with the same total shift −3. Thus the operation is well defined on their antisymmetric colour combination, a weak singlet of hypercharge +1 in this dictionary. Equal responses on those permutations do not by themselves verify preparation of that singlet. They give the same detector answer on a mixture. The vacancy defines zero.

| Probe | Forward phase in radians | Simulated interval |
|---|---:|---:|
| First colour | +0.149170 | 0.14662 to 0.15149 |
| Second colour | +0.149170 | 0.14674 to 0.15161 |
| Third colour | +0.149170 | 0.14637 to 0.15124 |
| Colour determinant | +0.447511 | 0.44335 to 0.45102 |
| Upper weak | 0 | −0.00204 to 0.00210 |
| Lower weak, held | −0.447511 | −0.45101 to −0.44333 |

**The finite implication.** In the [gauge paper's phase convention](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1487-L1508) the neutral generator is aT₃ + bY. The unit singlet reads b, the upper reads u = (a−b)/2, and the lower must read −b−u. The exact zero follows from the zero shift of the restored upper circuit. Together with nonzero b this gives a = b. The held sign and magnitude follow before measuring the lower branch. With only the finite simulated data, the forecast spans −0.45312 to −0.44131 radians. Exchanging the two weak labels in the preparation moves the nonzero response into the previously silent slot. A pure hypercharge response would give −b/2 for both weak probes. A zero interaction would miss the singlet.

**Two ways to read the phase.** The receiver sums electric differences around the rim at comparisons 0 through 12 and multiplies by −1/3. This gives magnetic contrast B = 252780565652/94143178827 at 13. It was zero at the first update. For the actual loop translation n, the signed phase is −nB/18. Independently, write z for the propagated positive circuit displacement and β for the meter displacement calculated from its actual rim current in the [oscillator calibration](QUANTUM.md). The complex fringe is

    exp(−‖β‖²/2) exp(i φ),     φ = 2 Im(z†β) = −nB/κ.

The last equality follows by inserting the mode coordinates. The two terms proportional to the electric coordinate cancel in the imaginary part. The surviving magnetic coordinate is the measured face sum. The phases are inside ±1 radian. Sender reversal changes their signs. On the selected antisymmetric source the one-arm fringe is real and even under probe reversal, as follows from the same displacement formula. The two charged probes give 0.619105 and 0.618092. A sign claim from those two values alone would be unwarranted. The phase table uses the definite directions on matched replicas. The next test compares amplitudes on the selected radiation itself.

## Does a receiver click when the field returns to vacuum?

Follow the same pulse from the sender's antisymmetric outcome. At comparison 13 put the detector's determinant and lower operations on the two arms of a single balanced controller. In the parked frame they give displacements β and −β. Fix the relative phase by the parked comparison. Record the receiver's difference port. Separately ask the [supplied joint occupation meter](../../../../openwave/row_02/closed_field_work/README.md) whether all active radiative modes have returned to the parked vacuum. The meter uses a calibrated displacement reference. Compare the two records on each trial. This is a joint comparison across the chart. A local port click alone cannot certify vacuum.

| Input or control | Difference port and vacuum together per 4,194,304 trials |
|---|---:|
| Selected packet | 155,993 |
| Blank | 0 |
| Symmetric source outcome | 0 |
| One quantum in the calibrated packet | 170,211 |
| One quantum perpendicular to the meter | 0 |
| One quantum perpendicular to the source in the two-mode test | 1,266,623 |
| Sender direction recorded | 57,599 |
| Receiver direction recorded | 77,999 |
| Receiver direction recorded, blank | 1,074,615 |
| Equal routes at the receiver | 0 |

The selected coincidence probability is **3.6888% to 3.7497%**. The two zero controls for the blank and the symmetric input each have an upper bound of 0.000182%. Keeping the receiver's route destroys the cancellation on blank trials. A wave perpendicular to the source can excite this meter even more efficiently. Thus the meter tests a projection and cannot identify the source unaided.

**Why the joint event is selective.** Under the stated calibration the operation at the difference port is K = [D(β)−D(−β)]/2. The vacuum comparison measures |⟨0|K|ψ⟩|². Every even occupation cancels. For one quantum in a unit packet f the probability is exp(−s)|β†f|² with s = ‖β‖². Thus the opposite meter currents give opposite vacuum transition amplitudes on the same quantum. For f = z/‖z‖ this is 4.05845%. For the selected superposition of z and −z, expanding both coherent arms gives exp(−s)|sinh(β†z)|²/sinh(‖z‖²) = 3.71232%. The replay obtains these probabilities independently by exponentiating the receiver displacement in number bases with 24 and 40 levels on the meter mode and its orthogonal complement. The receipt uses the latter. A click coincident with vacuum verifies a transition out of incoming radiation under these premises. The controller can exchange work. No passive atomic energy deposit is inferred.

## What can be inferred without assuming the source count distribution?

Let p be the incoming probability of exactly one quantum. If all excitations occupy the calibrated packet f, set t = |β†f|². If arbitrary modes can be occupied, set t = s. In the first case the row vector ⟨0|K restricted to occupation n has squared norm exp(−s)tⁿ/n! for odd n. In the second case the same norm follows by choosing the first basis mode parallel to β. Summing all odd terms above one gives exp(−s)(sinh t−t). Triangle and Cauchy–Schwarz bounds therefore give, even for mixed inputs by purification,

    P(click and vacuum) ≤ exp(−s) [√(pt) + √((1−p)(sinh t−t))]².

Insert the lower probability endpoint and take the smaller root in p. The separate face recurrence checks that this is the increasing branch.

* **At least 88.84% one quantum** for a packet confined to f, with t = 0.07919088. This support follows for superpositions of the two calibrated opposite displacements on the common vacuum. No relative number weights are used in the bound.
* **At least 0.276% one quantum** without that restriction, with s = 0.66847578. The camera does not give the stronger bound for unknown incident patterns.
* The previous [92.89% inference](QUANTUM.md) uses the sender's sign and the full two-route model. These analyses share premises. They do not multiply into stronger confidence.

The receiver thus supplies an independent observable for the finite occupation claim. Its inference still depends on the declared quantization, calibrated vacuum, coherent bookings and ideal detector. It does not force those declarations or establish the continuum photon pole. With the direction test removed, the detector has no signed calibration. With the return test removed, the definite-direction phases remain compatible with classical propagation. Neither design lifts the 3/5 rating. The missing spin and propagation tests require more than the signed response of a scalar to the same current.

## Reproduce

Use release `20261203-electric-seams-v1`, `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. With the [same environment as the camera replay](QUANTUM.md#joint-simulation-and-verification), run `python3 -B direction.py`, `python3 -B capture.py` and `python3 -B verify_direction.py` here. The first two print the JSON receipts. The third rebuilds the magnetic response from oriented rings and a separate positive matrix square root on all 188 faces.

The phase table uses 36 banks of binary signs and simultaneous two-sided Hoeffding bounds at 99%, with atan2 at the interval corners. The return test uses ten binomial banks with Bonferroni-adjusted Clopper–Pearson intervals at 99% across that test. Each setting uses fresh simulated draws. These probabilities quantify sampling noise in the specified instruments. They omit systematic error in the assumed controllers, gain, phase origin, time correspondence and vacuum meter. The archive authenticates geometry and source. It contains no such quantum detections. [Design history](DIRECTION_DESIGN.md)
