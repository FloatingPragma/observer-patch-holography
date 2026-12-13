# Do two separated fragments keep their low first-sweep cost?

**Every uninterrupted pair of sweeps costs more than 3.164 radians per sweep on average.** This holds for any initial preparation on each of the five fixed divisions. A window of four sweeps, or any multiple of four, costs more than **3.468** on average. A stationary product on the central division costs less than **3.482**. The [one-pass joined release](one_filter.md) averages below 2.768 over its first twenty sweeps. The comparison controls for the ability to rearrange without resetting the fragments.

[Calculation](continuous_split.py) · [Calibration](continuous_split.json) · [Independent checks](test_continuous_split.py) · [One-sweep reference](protected_split.md#calibration-independent-of-the-low-preparation)

## Compare the same visits over time

The twelve holders from 1557806156 to 1557806862 count the same four continuing records per sweep, waits included. Use the priorities in the receipt from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with fixed zero exterior and parked faces.

Suppress exchange on just the chosen dividing link throughout. Each side keeps its three colours in the alternating determinant, one lower and its share of the two uppers and two vacancies. The [neutral permutation reduction](protected_split.md#calibration-independent-of-the-low-preparation) intertwines every visit, so it applies at every delay. Allow arbitrary coherent inputs and mixtures including entanglement across the division. Leave both fragments free between visits. On fresh copies choose a sweep uniformly from the window and use the [visit-cost instrument](protected_split.md#what-the-holders-compare) at the actual pre-visit stops. The squared electric cuts and odd exchange signs give a binary frequency equal to the total mean divided by 32. Start at count 4m with the original layer order. No earlier detector acts on the measured copy.

For one side write U for its sweep, including waiting phases, and D for its four visit costs pulled back to the input. The k-sweep instrument prices

    Dₖ = (D + U† D U + ⋯ + (Uᵏ⁻¹)† D Uᵏ⁻¹) / k.

The two operators on independent factors add. Their minimum is the sum of minima, attained on a product. Here are the numerical minima in radians per sweep.

| Left + right | Two sweeps | Three | Four |
|---|---:|---:|---:|
| 4 + 8 | 3.497788 | 3.705636 | 3.840099 |
| 5 + 7 | 3.253326 | 3.445850 | 3.529629 |
| 6 + 6 | 3.164264 | 3.358919 | 3.468402 |
| 7 + 5 | 3.297149 | 3.502913 | 3.547164 |
| 8 + 4 | 3.530498 | 3.725492 | 3.840334 |

For each side the calculation uses a Rayleigh quotient z, then factors the full matrix Dₖ − (z−.00001)I with absolute row residual below 10⁻⁸. Allow .0001 total operator error per reconstructed side, including this residual. Subtract .00022 per pair. The three floors are 3.164, 3.358 and 3.468. They are conditional on this calibration accuracy.

Partition any k ≥ 2 into twos and threes. Each block begins with some allowed input, so the mean exceeds 3.164. Multiples of four admit the stronger partition into fours. The same bounds apply to classical mixtures of fixed divisions. Releasing new minimizing copies every sweep would cost below 2.872 on the central division. A coherent sum over cuts under a common **joined** evolution requires a [different comparison](double_port.md).

## A feasible stationary comparison

Take one upper and one vacancy on each six-holder side. Select the sweep mode near exp(−1.4854 i) on each. The two calculated means are each 1.740746, consistent with the independent [stationary calibration](fragment_meter.md). Their product never needs a reset.

For each normalized candidate x with numerical eigenvalue z write A = U−zI. The code checks ‖Ax‖ < 10⁻¹² and factors A†A + xx† − 10⁻⁶ I. Assume total residuals below 10⁻¹¹ on Ax and 10⁻⁷ in operator norm on the factor comparison. On x-perpendicular inputs the squared singular values are bounded below in quadratic form by 9 × 10⁻⁷. Thus at most one eigenline of U can lie within distance .0009 of z. The residual gives existence and bounds the norm outside this line by 10⁻¹¹/.0009. With ‖D‖ below 100, this shifts the expectation by less than .00001. Including .0001 per side for the price calibration still gives the upper bound 3.482.

These estimates compare visit means for specified controls. They leave open a conserved energy of escape, the cost of physically cutting the link, and the probability of breakup. A [late single sweep](../row_15/clock_alias.md#what-happens-to-the-price-later) can exceed the attainable single-sweep minimum. The [2,000-sweep comparison](late_cost.md) tests the uninterrupted alternatives separately.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.continuous_split"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_continuous_split"
~~~
