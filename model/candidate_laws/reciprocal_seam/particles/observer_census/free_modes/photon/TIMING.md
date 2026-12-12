# Can one home loop send both patterns?

**Yes. Observer 1557806150 can prepare the second orthogonal one-quantum pattern using only the six exchanges around face 67.** Each alternative takes that circuit once, in either direction, at one of 512 possible appointments. A supplied controller combines the alternatives coherently. The charge never visits a receiver. The selected packet has the same probability on every frequency as the original one-quantum packet.

The receivers also find a difference. Radiation can arrive before the last opportunity to send. The relative phase measured on neighbouring loops 75 and 72 separates the preparations in opposite directions at two later comparisons. The source has changed the temporal shape of the signal. This pair therefore fails to isolate polarization at one independently measured momentum. The photon score stays 3/5 and OW-29 stays Partial.

[Design and prior exploration](TIMING_DESIGN.md) · [Simulation](timing.py) · [Source settings, receiver addresses and counts](timing.json) · [Independent check](verify_timing.py)

## One charge at home

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [previous source](SOURCE.md) staged a charge across 103 loops. Here all alternatives take the [original rank-49 route](QUANTUM.md) or its reverse. Both restore the material labels. There are no receiver visits by the charge. The balanced receiver on face 75 remains in place.

Use 512 opportunities separated by nine free comparisons, a span of 4,599. Count on each participant's own declared schedule and match by appointment. No conversion to physical time is assumed. The common reference is the parked arm evolved over the same schedule. The controller supplies coherence between times and orientations, erases their labels and compensates their parked phases. This requires continuing comparison records and coherent control over the entire span. The archive supplies the geometry and birth, without those controller records.

Let z be the positive displacement from one circuit and U the [free step](DELAY_PAIR.md). An opportunity t comparisons before the end contributes zₜ = Uᵗz. Use the three phase groups of the [distributed experiment](SOURCE.md) to specify exactly the same orthogonal unit target g. With t = 0,9,…,4599 solve

    Σ cₜ zₜ = g.

The source excites 100 simple lines. The phase advance on each is distinct. For consecutive times the 100 by 100 Vandermonde matrix is invertible, proving reachability in the one-quantum sector. This alone says nothing about the selection rate. The longer schedule was chosen after exploring conditioning and occupation. The least-norm solution in the receipt has a temporal matrix condition number of 11.66 after dividing out the original line amplitudes. The normalized one-quantum direction agrees with g within 10⁻¹⁰ in norm. This is a numerical preparation check.

On each time branch take the difference of its two opposite coherent displacements divided by two. Give it weight cₜ exp(‖z‖²/2) divided by the sum L of the absolute weights. With Bᵢⱼ = zᵢ†zⱼ and D = c† sinh(B)c using entrywise sinh, the selection probability is D/L². The conditional probability of one quantum is 1/D. These follow from the odd occupation expansion in the [matched detector calculation](MATCHED.md).

* The controller predicts **0.2992% selection** and **98.23% one quantum given selection**. The simulated selection bank recorded 403,091 successes in 134,217,728 attempts. The 98.23% is a model prediction, separate from a lower bound inferred from independent receiver counts.
* Retaining the appointment label while preserving interference between the two directions within each appointment gives a mixture weighted by |cₜ|² after selection. Given one quantum, the target overlap probability falls to **5.33%**. The frequency weights alone cannot detect that change.

## What the receivers record

On separate copies, observers 1557806168 and 1557806192 read their opposite electric words one free comparison **before** the last opportunity. They subtract the parked mean and scale by the vacuum width to obtain X. A binary meter reports positive with probability (1 + cos(1.4 X))/2. Both ends assign the same probability. The source outcome is ignored, so the time alternatives mix with probabilities proportional to |cₜ|. The last opportunity has made no send yet. Gaussian vacuum averaging multiplies the cosine of each signed displacement mean by exp(−1.4²/2).

| Preparation | Positive counts | Probability interval |
|---|---:|---:|
| Parked until the final opportunity | 92,286,161 | 0.68744–0.68773 |
| Coherent timing program, sign ignored | 90,999,422 | 0.67785–0.67814 |

This comparison distinguishes the running program from waiting. It cannot sort future successful trials or date the first arrival. In particular the end of the program is an invalid emission time for ranging.

After the final opportunity, compare the two adjacent rims 75 and 72. Their common endpoints are 1557806169 and 1557806886. Use the [two-rim detector](ACCEPTANCE.md) with four relative phases. If u and v are the individual complex success amplitudes before controller normalization, the four joint probabilities are proportional to

    |u + v|², |u − v|², |u − i v|², |u + i v|².

Subtract the second from the first and the fourth from the third to read the real and imaginary parts of u* v with the same positive scale. Take the angle of that pair. The reading includes every odd occupation of the selected source and the joint vacuum check. The step and detector calculation for the one-quantum part alone differs by less than 0.000002 radians in all four cases.

| Comparisons after the final opportunity | Original packet, radians | Timed packet, radians | Timed minus original |
|---|---:|---:|---:|
| 13 | −1.599 to −1.566 | −1.104 to −1.068 | +0.463 to +0.531 |
| 49 | −1.584 to −1.557 | −2.090 to −2.043 | −0.533 to −0.459 |

Difference intervals use the unrounded endpoints. A single fixed offset of the two instruments cannot account for both differences. This tests the relative phases of receiver transition amplitudes. Neither an angle of propagation nor a physical wavelength follows without an independent spatial calibration.

Each setting uses 134,217,728 fresh simulated trials, selected trials for the terminal phase banks. The 19 binomial banks use two-sided Clopper–Pearson intervals with error 0.01/38 per tail. The simultaneous 99% coverage is for counting noise only. The two-rim readings assume controlled route erasure, phase stability and the calibrated vacuum across all monitored modes. The calculation does not establish those calibrations from the law.

## Why simply shortening the launch window fails

For coherent sums of single visits to this loop, write P(w) = Σ cₜ wᵗ. On each active line the one-quantum amplitude is multiplied by P evaluated at its own free phase. Exact preservation of normalized frequency weights requires |P| constant at the 100 distinct phases proved in the [source calculation](SOURCE.md).

With all opportunities in comparisons 0 through 49, multiplying |P|² minus that constant squared by w⁴⁹ on the unit circle gives a polynomial of degree at most 98 with 100 roots. It vanishes identically. If two or more coefficients were nonzero the furthest separated pair would give a nonzero extreme autocorrelation. Only a single delay remains.

No such delay is orthogonal to the original. For n from 1 to 49 the imaginary overlap before normalization is proportional to

    eᵀ K Sₙ₋₁(I − K/18) e,

where e selects face 67 and S is the Chebyshev polynomial of the second kind. This follows from sin(nθ) = (ν/3) Sₙ₋₁(cos θ) with ν² = K − K²/36 on each line. The verifier checks all 49 numerators as nonzero integers by scaling order j by 9ʲ. Delay zero has unit overlap. This excludes exact orthogonal matching in that window. It does not prove 4,599 comparisons necessary.

## What remains open

For every individual frequency, the temporal preparation multiplies **all** receiver amplitudes by the same scalar. Any two linear receivers therefore see proportional columns at that frequency. The second pattern uses phase differences *between* frequencies. The [free gauge result](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L2050-L2065) calls for independent transverse responses at one physical momentum. Identifying the two time programs as those polarizations would assume the missing correspondence.

From the [camera environment](QUANTUM.md#joint-simulation-and-verification) run `python3 -B timing.py` and `python3 -B verify_timing.py`. The verifier propagates in face coordinates, sums 1,024 signed coherent source alternatives explicitly, checks the early signal by the real electric recurrence and reproduces the 19 banks. The scripts share the calibrated camera and booked routes.
