# Can two work readings predict which way a prepared wave moves?

**On the original charged chamber, two earlier work readings predicted a reversal at two independent radial counters.** With the grating set to 8, population initially flowed outward through both counters. At setting 64 it flowed inward. The forecast for the signed ratio was **−1.594 to −1.564**. Ada and Bea independently decoded **−1.590 to −1.562** at cut 32 and **−1.586 to −1.572** at cut 64. A second energy measurement on the very same preparation gave work **423.259 to 423.269**. A free relativistic momentum mixture could account for the three earlier works on this original preparation. With the same mixture and an additive impulse, its new reading had to be **at least 838.744**. [Registered comparison](PLAN.md) · [Forecast from the old books](forecast.json) · [New readings and controls](readings.json) · [Six observer comparisons](replay.json) · [Play the experiment in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=energy-closure)

## What did Ada and Bea actually read?

Use matched preparations of the same lowest radial p-mode of the charged chamber. Apply a positive or negative phase grating at fixed strength. One instrument measures signed survival amplitudes against the established phase reference. Another reads the fraction of the wave beyond a specified radial cut after a short hold. The second instrument computes that fraction by propagating the prepared amplitude and summing its exterior squared magnitudes. The work and population experiments use repeated preparations. The experiment supplies both instruments and the conversion of squared amplitudes to population.

All three preparations ran on the bounded Level 202 six-station v0.1 circuit with 462,694 ordinary transfers per arm. Ada at 0 and Bea at 5 decoded the same 26 signed 24-bit reports from their own paid books. Their 26 nominated sample appointments spanned credits 2–77 for Ada and 7–181 for Bea. The signed values arrived later through the funded encoder. The first and last complete reports were readable at Ada’s credits 5,077 and 51,277, and Bea’s 11,154 and 102,954. The sub-receipt hold times belong to the numerical instrument. The transport reproduces the earlier training books and all fourteen earlier signed bound-mode recoil words before the new readings. [Native books](books.json) · [Carrier and source gate](../outer_binding/carrier.py) · [Earlier recoil measurements](../../openwave/chamber/books.json)

| Radial cut, immediately past the named bin | Initial current at 8 | Forecast at 64 from old work and the low current | Measured initial current at 64 |
|---|---:|---:|---:|
| 32 | +0.7113 to +0.7190 | −1.1456 to −1.1128 | −1.1308 to −1.1231 |
| 64 | +1.4942 to +1.5019 | −2.3930 to −2.3376 | −2.3691 to −2.3614 |

Currents are signed exterior-population changes per unit of chamber dwell. Every printed interval is rounded outward. The control that alternates the signs on neighbouring sites preserves the initial population at every site. It reversed both measured currents and reversed the work at 64 to **−423.270 to −423.260**. A second control raised the Hamiltonian by three reference-energy units. All 16 population words on each observer’s page remained identical, as did the direction and ratio of the currents. The independently referenced zero-kick energy *changed* by **2.9953 to 3.0047**. This control separates spatial motion and recoil differences from the energy measured against a supplied phase reference.

## Why the two instruments can test each other

Let θ be the phase advance on one radial link at grating setting 8 and k the grating setting divided by 8. The supplied kinetic operator has identical real nearest-neighbour links. The initial amplitude is real. A diagonal binding potential can have any shape. An impulse changes only the phases. Summing the bond contributions to the kinetic energy gives W(k) = A[1−cos(kθ)]. At any one cut the exterior probability changes initially at J(k) = B sin(kθ), by the discrete continuity equation. The factor B can differ at the two cuts. If hopping on that cut is ℓ and the two initial site amplitudes are u and v, then B=−2ℓuv.

The previous work readings at 8 and 16 give x=cos θ=W(16)/(2W(8))−1. The previous absolute energy, mass, well depth and physical distance per bin drop out. With c₂=2x²−1 and c₄=2c₂²−1,

- J(64)/J(8) = 8x c₂ c₄.
- W(64)/W(8) = 8(1+x)(1+c₂)(1+c₄).

Both are single-valued in x even if different grating spacings give the same cosine. This yields the held work interval **420.712 to 425.577** and the ratio above. The detector’s absolute population gain and a common conversion of its time unit cancel from the ratio. Commissioning the finite holds still requires a bound on the product of dwell and Hamiltonian norm.

A competing account takes the grating to translate continuum momentum by a fixed linear increment. For one initially moving particle the kinetic energy is convex along that line, including for a relativistic energy √(m²c⁴+c²|p|²). Symmetrizing the positive and negative kicks, averaging over an arbitrary common distribution of masses and momenta, and subtracting the baseline preserve convexity. A position-only potential unchanged in expectation by the kick also cancels. Extending the secant from 16 to 24 gives W(64) ≥ 6W(24)−5W(16). The original preparation fails that bound by **more than 415.47** chamber energy units, including the converter and finite-delay errors. A momentum-dependent interaction, a different input distribution at each setting, or a nonlinear correspondence between the grating and physical momentum lies outside the comparison. An individual local probability current can contain interference, so the convexity test uses measured work.

## Finite holds and error bounds

For each sign measure the exterior population P at t=1/16,384 and t/2. Set D(t)=[P₊(t)−P₋(t)]/2. Reality of the unpulsed mode, generator and aperture makes this the odd part of the time signal. Its derivative at zero is the outward current. The meter estimates J=[8D(t/2)−D(t)]/(3t), cancelling the cubic term. The initial data and supplied operator obey ‖H‖<M=1,024, checked by the tridiagonal row-sum bound. For an aperture projector P the norm of i[H,P] equals that of the off-diagonal block between the aperture and its complement, at most M. Expanding to fourth order bounds the meter’s error by M(2Mt)⁴/288 + 3/(2Gt) + 10⁻⁶, below 0.0038 at gain G=8,388,607. The final term is a numerical allowance. The acquisition also compares independent matrix-exponential and Taylor propagators before quantization and checks every reported word’s distance to its rounding boundary. The energy reader uses the established short-hold error bound and both observers’ original signed words.

The comparison advances the energy and dispersion tests of OW-02 and OW-30 on this apparatus. For OW-03, the reference-shift control shows exactly which absolute frequency remains free when work and motion agree. The grating, bound wave, probability readout and clocked numerical generator are stipulated. Inferring an electron rest mass still requires identifying and weighing the same freely travelling excitation in an independently calibrated detector. The radial coordinate in this instrument supplies no measurement of the spatial geometry of the free native flight.

Run these checks from this directory. Reading the archived books requires only standard Python. Native reacquisition also uses NumPy, SciPy and the candidate’s compiler.

```sh
python3 -B check.py --forecast
python3 -B check.py
python3 -B acquire.py
python3 -B cards.py
```

Two unresolved optical calibrations and the old work readings also predict the separate s and d responses, including a reversal of the total at fixed initial radial density. The predicted difference survives a change in the output energy that breaks the two absolute forecasts. [Optical test and its controls](optical_sum/README.md)
