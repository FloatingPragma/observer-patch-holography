# Fixed electric pulse, variable comparison pitch

**The probability of reaching the selected probe port stays flat.** Among those trials the comparison with an undriven copy resolves the prepared charge profile. Its squared form factor first crosses one half between 11/9 and 12/9 radians per cell. The same comparison gives the same crossing for a nonstationary preparation at equal density. These exploratory settings establish a scale dependence of the comparison. They give no evidence for a change in the intrinsic electric coupling.

[Reported rates](cell_probe.json) · [Calculation](cell_probe.py) · [Checks](test_cell_probe.py) · [Two opposite impulses](end_probe.md) · [Guide action](../row_30/end_action.md)

## What the observers compare

Use the five cells (1207,1204), (1192,1236), (1239,1238), (1244,1247), (1245,1237). The Level 4 archive supplies the contacts and their order, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. The reports here are simulated follow-ups. Place one lower among vacancies, with three positive colours held at 1, 2 and 3 and all electric writings included. Keep faces and other contacts parked. Prepare the lowest end mode of the guide action at f = 7. Read the five lower probabilities pⱼ on fresh copies. Each holder counts A within cells, then B across cells, including waits. Any delay adds one undriven sweep of two counts to both copies.

Supply a coherent controller uniform over the ten pairs (j,s) with j = 0,…,4 and s = ±1. For A alone, add s on the cut entering j from the left and −s on the cut leaving to the right. Omit absent cuts. Close each circulation on its recorded exterior return path, then undo both internal and exterior shifts before B. This preserves divergence. The shift must leave no identifying record. The calculation uses only the enrolled generator. Any extra placement-independent arm phase must enter the same calibration.

On intercell cut i the field is −3−f+3[lower cell > i]. The electric square divided by 108 therefore adds a scalar and s Πⱼ/18, with Πⱼ the projector onto cell j. This holds also at the ends after subtracting the outside value. A preserves each cell. For an outside sharp placement h, interfere the shifted A output u with the undriven output a in ports (a+u)/2 and (a−iu)/2. Twice each probability minus one gives the real and imaginary parts of the same unit scalar. Remove its phase before recombination. Skipping this step makes the apparent port rate at 11/9 more than nine times the calibrated rate.

Compare the sign to its odd port and the cell label to the normalized port with entries exp(ikj)/√5. Use separate runs for each k because the ports need not be orthogonal. After B compare the full selected guide to a fresh undriven copy by the antisymmetric projector (I−SWAP)/2. Exchange the electric records too. Count every miss in the denominator. Coherent control of these circulations, phase correction, port optics, identical pure preparations and the final comparison are supplied apparatus. The registered v4 visits determine each arm.

## Why the variation is entirely a profile reading

For any pure launch x and m = 5 the unnormalized selected output and the two rates are

    y = −i sin(1/18) BA Σⱼ exp(−ikj) Πⱼ x / m,
    P = ‖y‖² = sin²(1/18)/m²,
    W = (P − |⟨BAx,y⟩|²)/2 = P(1−Q)/2,
    Q = |Σⱼ pⱼ exp(−ikj)|².

P includes both swap outcomes. W requires the odd one. Neither the selected norm nor the overlap requires that the input remain stationary. For an equal superposition on adjacent cells, z = 1−4W/P reads cos k independently of pulse strength. This calibrates the pitch magnitude on [0,π] under the supplied uniform phase progression. The sign remains unresolved. A single sharp point gives W = 0 at every pitch.

| Pitch magnitude | P per attempt | W per attempt | Q |
| --- | ---: | ---: | ---: |
| 0 | .000123330 | 0 | 1 |
| 11/9 | .000123330 | .000029677 | .518739 |
| 12/9 | .000123330 | .000031970 | .481547 |

Let c_d = Σⱼ pⱼ pⱼ₊d. Then Q = c₀ + 2 Σ_{d=1}⁴ c_d T_d(z) with Chebyshev polynomials T_d. On 0 ≤ z ≤ 1 the derivative divided by two is at least c₁−3c₃−16c₄ > .034, using the separate sharp profile. Thus the crossing is the first. Reversing the field to −10 mirrors the profile with the same Q. At f = 0 the broader profile already gives Q below .034 at 11/9.

Flip the sign on the second holder of each cell. The charge probabilities and all immediate W agree, but the odd comparison of that preparation with its one-sweep successor exceeds .222. The end mode gives zero. After this delay the flipped preparation gives Q = .343772 at 11/9. If a record of j survives even unread, the arms instead add as probabilities and W becomes P(1−Σpⱼ²)/2, independent of k. These controls separate timing and coherence from the intrinsic interaction. Nothing here identifies the lightest charged excitation or proves a coupling onset for OW-23.

**Resolution.** As a sensitivity check allow absolute error ε = 10⁻⁷ per raw probability, including the arm fringes and each cell total, with other apparatus exact. The two fringes give complex error at most 2√2 ε. Unit normalization at most doubles it. Hence the selected amplitude error is bounded by δ = 4√2 ε, and either rate error including readout by ε+δ(2√P+δ) < 1.2×10⁻⁷. The two signs of W−P/4 have margins above 1.13×10⁻⁶. The adjacent calibration costs less than .006 in z. Since |T′_d| ≤ d², the forecast error including the cell probabilities is at most 1.24·.006 + (2+5ε)5ε < .0075, below the .0184 margin. These are tolerances on simulated probabilities, with no assumed sample size.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m "$p.cell_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cell_probe"
~~~
