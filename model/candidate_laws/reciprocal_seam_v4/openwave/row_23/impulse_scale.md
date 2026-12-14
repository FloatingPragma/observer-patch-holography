# Does shifting the charge before the flight differ from shifting it afterwards?

**Yes. The two charged encounters give translation responses 1.54875 and 1.15987 at the same electric step.** Separate comparisons at launch and reception already put them in disjoint ranges. The [local exchange test](../threshold_readout/charge_detuning.md#measure-both-coefficients-at-the-encounter) sees a common electric to exchange ratio. The responses measure a finite guide analogue of impulse over the flight. They do not assign a momentum transfer to a single contact.

[Calculation](impulse_scale.py) · [Port readings](impulse_scale.json) · [Checks](test_impulse_scale.py) · [Interaction calibration](turn_scale.md)

## 2a · Translate the lower by one cell

Use the [charged and marked flights](../threshold_readout/connected_scale.md#one-charged-launch) between 4174 and 175 on the 200-holder Level 4 guide, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Repeat the two explored settings d=.48 and 25/24 with the same lower packet about index 100 and the probe about 46. Keep the fixed exterior and all electric writes. Apply the [bridge circulation](../threshold_readout/charge_detuning.md) u=0,+1,−1 at 4927–4925 throughout the 415 continuing counts, including waits. Each holder counts from the agreed release. Remove the circulation before the terminal alignment. These are simulated follow-ups. The matched launch, coherent arms, inverse and forward calendar alignments and detectors are supplied.

Call the whole flight between aligned ports U. Let T move the lower two indices left in the aligned detector basis while retaining the probe's address. This is one cell, the period of the aligned pair of matchings. Include the changes of both electric links and use the same transported phase convention at both ends. A destination outside the guide or on top of the probe gets a distinct orthogonal failure record for each forbidden move. No amplitudes are dropped. The early shift is always legal because the lower initially occupies indices ≥80 and the probe <68.

Compare two coherent routes. Shift at launch in one arm and at reception in the other. Read the bright port after recombination, retaining matched addresses coherently. A failed shift contributes half its probability. Write ψ for the normalized launch and P for the bright frequency. Then

    P = ‖TUψ + UTψ‖²/4,         D = 2√(1−P) = ‖TUψ − UTψ‖.

A quarter turn −i on the early arm gives the second stored port. Neither route records an intermediate address. Require unit visibility on identical calibration inputs and no extra relative phase. At zero flight time both arms implement T so the first port must be certain. Reversing the arm sign changes P to 1−P without changing any terminal address frequency within either arm. This comparison requires calibrated phase transport.

**Why this tests motion.** For a packet of cell pitch k, translation multiplies its amplitude by exp(ik). An ideal input and output of sharp pitches therefore give D = 2|sin((kout−kin)/2)|. On a finite packet D measures the failure of translation to commute with evolution, including any boundaries and external forces. It is bounded by two. It vanishes for exact translation symmetry even when a charge travels. As a separate movement check, on unshifted copies accept the final lower at index x with probability x/199. The initial mean index is 100.06. At u=+1 it becomes 151.78 and 138.06 respectively. The holder labels define an ordered guide. No proper length per cell or laboratory momentum is assumed.

## Forecast the contrast without the early arm

On fresh copies compare each unshifted packet v with its own shift, obtaining brightness B and r(v)=2√(1−B)=‖Tv−v‖. Equivalently r² averages 4 sin²(k/2) over the Fourier distribution in the cell coordinate. To see this, extend each parity sequence by zeros, including the forbidden address at the probe, then apply Parseval's identity. The test uses the shift port alone. At launch r=.14543. Since U preserves lengths, the distances from the two arms to Uψ give

    |r(Uψ)−r(ψ)| ≤ D ≤ r(Uψ)+r(ψ).

This forecast does not assume joint trajectory probabilities for the two times. The bounds use copies without a shift at launch.

| u | d | r at reception | Predicted D range | Direct D |
|---|---:|---:|---:|---:|
| 0 | .48 | 1.56726 | 1.420–1.715 | 1.56161 |
| 0 | 25/24 | 1.21030 | 1.063–1.358 | 1.20524 |
| +1 | .48 | 1.55160 | 1.404–1.699 | 1.54875 |
| +1 | 25/24 | 1.17687 | 1.029–1.324 | 1.15987 |
| −1 | .48 | 1.34105 | 1.194–1.488 | 1.32155 |
| −1 | 25/24 | 1.33417 | 1.187–1.482 | 1.33291 |

Allow .0001 absolute error per port including rounding, with the preparations and alignment exact. Evaluate 2√(1−B) at both endpoints, rounding the bounds outwards. The direct D errors are below .0002 each. The endpoint intervals overlap at u=−1. Matching the launch settings alone cannot ensure a large separation. The nominal u=+1 results use the same unshifted flight as the separate [encounter sign measurements](../threshold_readout/charge_detuning.md), which at 10⁻⁸ absolute error per rare joint probability put χ/g between .01126 and .01232 for both settings. A local 25% increase confined to meetings instead gives .01422 to .01526. Neither ratio enters the endpoint inversion.

## A second prediction from three neutral flights

At u=0 predict both ports for the **charged lower** without its terminal readings. Compare the marked probe's own cell shift and the three [neutral controls](../threshold_readout/connected_scale.md#exact-prediction-from-other-flights). Use two isolated upper flights with the probe and lower envelopes, and one flight of two identical uppers. For the latter measure the average one-marker translation. In the symmetric description each ordered pair of distinct addresses has amplitude equal to the unordered amplitude divided by √2. Equivalently, randomly choose one of the two alternating matchings of adjacent cells, pairing like parities. For each paired set of addresses containing one upper measure its exchange sign in the desired quadrature. Score half the sum, with zero for empty or doubly occupied pairs. The mean equals the real or imaginary part of the average shift overlap since each link is selected half the time. Convert the score to brightness by adding one and dividing by two.

In the charged flight the sum of the two shifts is symmetric in the two labels. Its expectation splits equally between the symmetric and antisymmetric channels since the launch supports are disjoint. The first is the identical pair. The second evolves as the normalized exterior product of the isolated flights because the two occupied-site exchange eigenvalue equals the one-body determinant on each meeting. Orthogonality of the singles makes its sum of shift expectations the sum of their individual values. Thus, for each quadrature separately,

    B_lower = B_pair + (B_single1+B_single2)/2 − B_probe.

The calculated lower ports are (.38592049,.84128174) and (.63379380,.29838897), agreeing with the predictions within 10⁻⁹. Four times the individual error allowance covers the full comparison. Applying the same neutral predictor to the u=+1 probe fails by .1172 and .1343 in the worse quadrature. The electric step now distinguishes the labels. An impulse from that external step and the response to an encounter both contribute to D.

This isolates two resolvable guide translation responses and tests the local interaction in the same launch family. Inferring a running coupling requires an interaction change that survives the field, release and apparatus controls, and an independently identified lightest charged onset. No such onset follows from a whole-flight contrast or the [transferred local prices](price_transfer.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.impulse_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_impulse_scale"
~~~

The neutral replay uses Node and [the independent path calculation](../rest_reference/passage.mjs).
