# How quickly does a neutral coincidence travel?

**A bright fringe in the n-fold arrival rate traverses one two-link cell between 7n and 7(n+1) local records, for n = 1 through 8.** The same comparison predicts a maximum packet speed of 1/√(n²+1) cells per sweep on the calibrated family. Its inverse grows approximately linearly. This times a moving pattern. A localised body's first arrival and the masses of naturally occurring groups remain open.

[Simulated rates](cluster_flight.json) · [Calculation](cluster_flight.py) · [Checks](test_cluster_flight.py) · [Previous recoil comparison](pair_inertia.md)

## The clocks and three reports

Use the [Level 202 guide](../slice202/guide.json) from release `20261203-electric-seams-v1`, seed 2026120202, radius 13,952. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The contacts and priorities are archived. The coherent launches and terminal trials are supplied simulations. Use n identical neutral uppers among vacancies, zero electric readings and parked exterior. Each holder counts continuing records from release, including waits. Seven aligned records make one sweep. Apply the [inverse priority conversion](../calibration/INVARIANT.md) before release and its forward analyser after the stop. Each costs 40 layers outside the elapsed counts.

On separate uninterrupted copies stop at 0, 1, n and n+1 sweeps. Compare the **unconditional** rates p₋, p₀, p₊ of n consecutive uppers starting at indices 638, 640 and 642. The three starting holders are 1374904059, 1374904037 and 1374904047. Count every other word as a miss. Form

    X = 2p₀ − p₋ − p₊,      Y = p₊ − p₋.

The initial bright fringe has X positive, Y zero. For motion to the right the fringe reaches the next cell when X first crosses zero with Y positive. Reversing the prepared pitches makes Y negative. An incoherent choice of launch alternative gives X = Y = 0. For n = 1 the two checks at one sweep coincide.

| Uppers | Predicted sweeps per cell | Counts bracketing the crossing |
|---:|---:|---:|
| 1 | 1.433 | 7–14 |
| 2 | 2.283 | 14–21 |
| 3 | 3.237 | 21–28 |
| 4 | 4.225 | 28–35 |
| 5 | 5.228 | 35–42 |
| 6 | 6.238 | 42–49 |
| 7 | 7.253 | 49–56 |
| 8 | 8.270 | 56–63 |

Fractional values interpolate the measured phase on the stated branch. The observer clocks supply integer counts only.

## A finite launch and a withheld sign

Use the [ordered amplitudes](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) and set q = π/4. Take the lower branch at cell phase π−q and the upper branch at −π+q. This crosses the edge of the momentum interval. Divide each amplitude by its value on the central coincidence. Add them, truncate to the interval from 620 through 659+n inclusive and normalize. For reversal negate both cell phases on their respective branches. The incoherent control sums the two unnormalized outer products and divides by their total trace. It uses a preparation label since the truncated alternatives need not be orthogonal. The calculation sums the two-by-two Gram matrix over all increasing words by appending one occupied site at a time.

A rank can move at most two sites each aligned sweep. The 20-site guards include every predecessor of all three reports through nine sweeps. The exact [two frequencies](../calibration/INERTIA.md#the-same-exchange-fixes-the-two-frequencies) therefore apply to these outputs on the finite guide. Write d = ±1 for the chosen direction, m for sweeps and W for the squared norm of the truncated sum. The upper minus lower frequency is δ. The two branches' relative phase at cell j is 2dqj − mδ. Thus

    δ = 4 asin(sin(q/2)/√(n²+1)),
    pⱼ = [2 + 2 cos(2dqj − mδ)] / W,
    X + iY = (4/W) exp(i d mδ).

Use the argument at **one sweep** to predict the two later signs. The first quarter turn requires T = 2q/δ sweeps. At n sweeps X exceeds .000000317 and at n+1 it is below −.000000856 across the entire bank. At all nonzero stops dY exceeds .00000117. With absolute rate errors 1.01 × 10⁻⁹ including rounding and preparation, the one-sweep angular error propagated through nine sweeps stays below .0066 radians since 4/W exceeds .00000619. These are sufficient resolution assumptions. The [tests](test_cluster_flight.py) propagate the finite pair directly and check local predecessors and both directions at every size.

## What speed can this infer?

The ratio sin(δ/4)/sin(q/2) recovers the speed at the edge **assuming this family**. Indeed as the two momenta approach one another, δ/(2q) tends to 1/√(n²+1), the maximum group speed from differentiating the two dispersions. For n greater than one the relative gaps have exponentially decreasing tails there. A narrow wave packet on the alternating extension has this limiting velocity. The finite launches above extend across the detectors at release, so no causal front or transmission of a new message is measured.

A common price per upper cancels within each experiment. The speed identifies a size dependence for these particular coherent alternatives. It does not identify an archived excitation, establish a physical link length, match a face-field light speed, or turn the measured times into absolute rest energies. A group with nonzero electric writes or distinguishable tags requires a separate transfer argument.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.cluster_flight"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cluster_flight"
~~~
