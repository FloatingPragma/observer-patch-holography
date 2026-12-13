# An electric impulse on the same stationary charge

**Two copies of the charged end mode lose half their squared overlap between 11 and 12 units of opposite impulse.** The ten holders measure .51874 and .48155. The same crossing follows at every length of the repeated guide from five cells onwards at bias f = 7. This bias was selected **after exploring several settings**. At the earlier f = 0 the crossing moves with guide length.

[Raw swap probabilities](end_probe.json) · [Calculation](end_probe.py) · [Interval proof and controls](test_end_probe.py) · [End action](../row_30/end_action.md) · [Fixed-strength alternative](cell_probe.md) · [OW-23](../row_23/README.md)

## One visit before the charge can redistribute between cells

Use the five cells (1207,1204), (1192,1236), (1239,1238), (1244,1247), (1245,1237) of the [Level 4 guide](../row_30/waves.py). Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` supplies the wiring and priorities. These are simulated follow-ups. Each release has one lower among vacancies, three held colours, and the same exterior for every position. Faces and other contacts stay parked. The pulse, coherent preparation and whole-guide swap comparison are supplied apparatus.

For each f prepare identical independent copies of the unique mode below the interior band in the [finite action](../row_30/end_action.md). Use the **same launch** at every impulse. On separate copies record the cell probabilities pⱼ from sharp lower reports, numbering from j = 0 at the left. The original two-count sweep preserves this mode. For the probe, each holder counts only its first continuing record after release. That visit A exchanges inside each cell.

* Add +x in integer field units on all four forward intercell cuts in one copy and −x in the other. Each cut closes along its listed exterior return. Restore the circulations after A, keeping all exchange writes and no record of which location the lower occupied.
* Compare the two entire copies, including internal electric readings. Count the antisymmetric outcome with probability W. Every pair enters the denominator. The score C = 1 − 2W is the squared overlap for pure copies. Each copy's exterior price is a scalar that drops out.
* Calibrate each neighbouring pair independently by launching equal coherent weights on its two first holders. That swap gives cos k = 1 − 4W_pair. Read the magnitude on [0,π]. The test uses a common orientation and short branch. Integer pulses cannot resolve whole turns. A sharp lower gives C = 1 at every setting.

Moving the lower right by a cell increases one illuminated cut by three. The signed difference of its two electric prices is 4xE/108, so the difference rises by k = x/9 radians per cell. The phase is constant within a cell and commutes with A. Every cut keeps the same shift for every exchange history. The [test](test_end_probe.py) checks the return paths and the corresponding operator on all ten inputs. Thus

    C(k) = |Σⱼ pⱼ exp(−ikj)|².

This is the electric impulse form factor squared. The adjacent receivers measure the relative phase gradient, in radians per cell. The apparatus changes the electric impulse to scan that gradient. The experiment does not establish a wavelength in metres. Unlike the [stationary profile response](static_profile.md), this comparison needs no change of preparation with the probe.

| Bias f | C at x = 1 | C at 5 | C at 6 | C at 11 | C at 12 | Odd rate on asymmetric pulse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | .99244 | .83637 | .77892 | .51874 | .48155 | .097890 |
| 0 | .97691 | .53968 | .40163 | .03384 | .03196 | .205247 |
| −10 | .99244 | .83637 | .77892 | .51874 | .48155 | .067646 |

**Reserved comparison.** Reflection f ↦ −3−f reverses p and leaves the entire uniform scan unchanged. Use opposite vectors ±(7,−8,12,4) on the four cuts. Replace kj by the cumulative sum of the signed adjacent phases from the uniform calibrations. The unprobed locations and the calibration predict all three odd rates within 10⁻¹³ in the simulation. This distinguishes the two ends without fitting an interaction to either.

At absolute error ε = 10⁻⁵ per probability, a score costs 2ε. For each reserved step the cosine costs 4ε and the sine stays above .4, so each phase costs at most 10ε. With five cell rates the complex sum costs at most 45ε. The predicted odd rate costs at most 45ε + (45ε)²/2. These are sensitivity requirements at the given preparation and orientation, separate from numerical replay.

## Why the crossing stays between these two impulses

This is a statement about **integer probes** on any repeated open guide with the same A and B visits, biases, end waits and pulse construction. The deposited wiring establishes five cells only. Use the terms p, μ², L and R of the [end action](../row_30/end_action.md#derive-the-boundary-terms-from-the-waits). Here p without a subscript is the exchange probability. At f = 7 let d = 51/216, Rv = −χv with v normalized, and set

    α = p/(p+χ),     q = α²,     h = μ² − χ(1−α).

The interval check gives L positive, R with one negative direction, and .32290 < q < .32291. Thus at most one eigenvalue of the stiffness K lies below μ². On m cells numbered from the right by r = 0,…,m−1 take the normalized comparison vector

    uᵣ = √[(1−q)/(1−qᵐ)] αʳ v.

In (K−hI)u the entire interior and right wall cancel. The remote left wall gives the residual norm

    ρ = √[(1−q)/(1−qᵐ)] α^(m−1) ‖(L−χαI)v‖.

Set e = ρ/(μ²−h). It decreases with m, lies below .004802 at five cells and below .00273 from six on. Since e < 1 a mode below μ² must exist. Expanding in the eigenbasis bounds the norm outside that unique ray by e. K commutes with the sweep, so the ray is stationary. The trace norm between its projector and that of u is at most 2e. The complex expectation of a phase of modulus one therefore changes by at most 2e.

The comparison amplitude has magnitude

    Gₘ(k) = G(k) |1−qᵐ exp(−imk)|/(1−qᵐ),
    G(k) = (1−q) / √[(1−q)² + 4q sin²(k/2)].

It lies between G and G(1+qᵐ)/(1−qᵐ). G decreases for 0 ≤ k ≤ π. Use the lower bound at 11/9 for every x from 0 to 11. At 12/9 use the upper bound for m ≥ 6 and the exact finite factor at m = 5. Including 2e before squaring gives C > .5050 through 11 and C < .4951 at 12 for all m ≥ 5. This bound is conditional on the repeated construction and its exact calibration.

## What fixes this scale?

The bias and end waits select a charge distribution. A different supplied bias can give a different scale. For f = 0 the first sub-half integer is 6 at five cells and 3 at ten in the repeated schedule. The end mode at f = 7 has a much shorter tail. Its weak dependence on the distant end leaves the near end essential.

A second launch multiplying alternate cells by −1 has the same location probabilities and gives **every** sudden score above. Compare an undriven copy after a full sweep with the launch. Its odd rate is .24643 at f = 7, while the stationary mode gives zero. Thus even the calibrated crossing cannot identify stationarity by itself. The result gives a spatial form factor of a prepared boundary excitation at constant microscopic price 1/108. Identifying the lightest physical charged excitation and deriving a change of effective coupling attributable to it remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.end_probe" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_end_probe"
~~~

Omit `--mounted` to replay the deposited wiring alone.
