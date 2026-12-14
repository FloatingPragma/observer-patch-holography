# Can a different momentum scale account for the pressure?

**No smooth momentum calibration alone works on the tested band under the ordinary group and work relations.** At two pitches on the same six holders, the two branches demand incompatible conversions between score and stress. Even if only the averages are physical, an independent four-holder comparison breaks the predicted relation. The test permits different nonlinear momentum functions on each branch.

[Probabilities](momentum_work.json) · [Calculation](momentum_work.py) · [Exact pressure and independent integration](test_momentum_work.py) · [Earlier affine test](standing_strain.md)

## 2a · Measure each branch separately

Use the [standing-wave experiment](standing_strain.md) on 288–291–290–481–483–480 and its four-holder control with 483 and 480 held out. Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior, charges and priority order. One sweep is A then B, two continuing records including waits. The 288 pulse identifies each phase relative to the all-equal word. The [independent current measurement](../row_27/cell_current.md) gives the magnitude v for the repeated interior. Applying it to the four-holder guide assumes the same local dispersion.

Supply each of the two normalized sweep eigenmodes separately on fresh copies. An individual mode is stationary through the full sweep. It can change at the first count. Use common bases drawn uniformly from the four [specified bases](one_visit.md). At counts 0,1,2 compare each adjacent pair's terminal colours. Write p=1−2 Pr(equal) and N for the number of released holders. Use the odd probabilities directly before the respective active turns. The [balance identity](stress_balance.md) gives integrated pressure S=Np₀₁ at count one and Q=S+2Σp over the sweep. The six-holder calculation also checks Q using the [three-stop measurement](mechanical_wall.md#2a--restore-the-same-score). Count two recovers the count-zero pair rates.

| Pitch | N | v | Q low | Q high | S low | S high |
|---|---:|---:|---:|---:|---:|---:|
| π/3 | 6 | .654654 | 2.177124 | 4.822876 | .933053 | 2.066947 |
| π/2 | 4 | .577350 | 1.267949 | 4.732051 | .422650 | 1.577350 |
| 2π/3 | 6 | .447214 | .563508 | 4.436492 | .112702 | .887298 |

Label the two branches s=−1,+1 in increasing phase order. For k on [π/3,2π/3] the continuation of the [one-marker score](phase_source.md) and measured dispersion is

    θₛ = π/2 + sω,     cos ω = (1+cos k)/2,     v = dω/dk,
    Q̄ = 3+cos k = 2/(1−v²),     Qₛ = Q̄ + 2s sin ω.

At the three measured pitches each individual pressure satisfies Sₛ=Qₛv². The integer check on each sine and cosine plane takes traces of N times the end odd projector minus v² times the score, both alone and multiplied by the score. Both traces vanish and the scores are distinct. This fixes both diagonal readings. The subsequent exclusion uses pressure only at the measured pitches.

## 2b · A test independent of the momentum convention

Test the following identification on one smooth band, with fixed positive unit conversions A,C,D.

* The energy has derivative Eₛ′=A Qₛ′. A constant energy offset per branch is free.
* The group relation is Eₛ′=sCv pₛ′, with prime denoting a pitch derivative. The sign is for the positive-k component. For its reflected partner the group velocity reverses. In a standing pair pₛ can denote half the momentum difference of the two directions.
* Under an adiabatic strain at fixed occupation, momentum times length is constant. At fixed clock calibration and dispersion the virtual work is therefore D Sₛ=sCv pₛ. This assumes no additional support, boundary or transverse work. It follows for a standing mode by averaging the two directional works.

These are physical hypotheses. The measured zero net flux of a standing wave is distinct from its two travelling components. Neither a smooth interpolation between the measured settings nor an adiabatic length change was observed.

### A single branch

The first two hypotheses fix the momentum up to one integration constant. With λ=D/A put

    G(v) = 2v/(1−v²) + 2 atanh v,       H(k) = k+sin k.
    s C pₛ/A = G(v) + s H(k) + cₛ.

Indeed dQ̄/v = 4 dv/(1−v²)² = dG and 2 d(sin ω)/v = 2 cos ω dk = dH. Thus the work relation requires a straight line with slope λ between Xₛ=Sₛ/v and Fₛ=G+sH, with arbitrary intercept. This is a necessary condition even without assuming pₛ locally invertible everywhere.

**Two pitches on the six holders already conflict.** Since Xₛ=Q̄v+s sin k at the measured settings, both branches have identical changes of X between π/3 and 2π/3. Their changes of F differ by 2π/3. The inferred λ values are **2.407686 for low and .622569 for high**. A separate momentum origin on each branch cannot affect either difference.

### Only the paired mean

Relax both energy and work to conditions on the arithmetic means alone. Keep the individual group relations. Set p=(p₊−p₋)/2. Then A Q̄′=Cv p′ and D S̄=Cv p. No division of the total energy or pressure between the branches is needed. The same line test follows with X=S̄/v and F=G. At the measured settings X=2v/(1−v²), so dG/dX=2/(1+v²) decreases strictly with X. The three points cannot be collinear.

| Required work relation | Slope from six holders | Four-holder F minus prediction |
|---|---:|---:|
| Low only | 2.407686 | .202384 |
| High only | .622569 | .113250 |
| Paired mean only | 1.515128 | .038237 |

Thus even permitting separate conversions for the branches does not fix the four-holder comparison. This check assumes unchanged interior units and no guide-size correction.

**Sensitivity.** At the exact pitches, allow .00021 absolute error per speed and .00001 per match frequency. A conservative pressure allowance is .00024 including the earlier [short echo](short_echo.md). The resulting X and F errors are below .0021 and .0026 respectively. In every row the two adjacent slopes differ by more than .13. Their individual errors are below .041, using a minimum X separation of .425 and nominal absolute slopes below 2.84. The [tests](test_momentum_work.py) also integrate Qₛ′/v independently. These bounds assume the stated continuation, operation and branch preparations.

## What energy would obey the relations?

Instead keep the measured pressure law Sₛ=Qₛv² throughout the band as an **extra hypothesis**, and drop Eₛ′=A Qₛ′. The work and group equations force

    C pₛ / D = s Qₛv,
    d(Eₛ/D) = v d(Qₛv),
    Eₛ/D = Q̄ − ln Q̄ + s(2 sin ω − ω) + constant.

The last equality follows from v d(Q̄v)=(1−1/Q̄)dQ̄ and v d(sin k)=cos k dω. These momenta are locally invertible on the tested band. Indeed Q̄v=√((2+cos k)²−1) has derivative of magnitude greater than sin k, which exceeds |cos k| there. A common choice of integration constant gives a compact spectral function

    E(θ)/D = Q(θ) − θ − ln(1+sin θ),
    Q(θ) = 2−2 cos θ+2 sin θ.

This convention would give zero at θ=0. The test does not fix the integration constants. The expression applies to each mode before averaging. Its paired mean changes by 1−ln(7/5) between the two six-holder settings while the measured mean phase stays at π/2. It consequently cannot serve as a common rescaling of the sweep phase. Conversely, taking that phase as energy in the group relation would force an affine momentum, already excluded by the [standing-wave test](standing_strain.md).

This inverse construction gives a target for an independent clock or work experiment. It supplies no new term of the repair rule. The alternative of a change in the dispersion during strain, a different stress or additional boundary work remains open. The physical source in the [area comparison](angular_area.md) still needs independent normalization.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.momentum_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_momentum_work" "$m.test_standing_strain"
~~~
