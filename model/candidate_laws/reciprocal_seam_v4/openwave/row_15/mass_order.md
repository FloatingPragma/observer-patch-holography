# Does a two-sweep phase distinction fix which launch costs more?

**No.** Every neutral-nine launch gives a higher score than every positive-nine launch on a calibrated phase comparison. For any one pair, even requiring a common nonnegative generator with spectral width less than one turn permits either order of the mean energies. Allowing whole turns gives two common generators that order **all** the pairs oppositely. Both reproduce every full-sweep return.

[Port readings](phase_price.json) · [Measurement](phase_price.md) · [Exact checks](test_mass_order.py) · [Distinguishing the launches and splits](../row_13/phase_witness.md)

## What differs after eight counts

Use the [same six signed preparations](free_beat.md#one-guide-two-choices-of-preparation) on the twelve holders from 1557806156 to 1557806862. Keep the mobile companion, all writes and the calibrated reference. The holders compare four continuing records including waits per free sweep U. These are simulated releases on the recorded Level 202 wiring, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

For any separately chosen minority amplitudes or mixtures within N and P, define the score

    z = (4 + 3i)/5
    f(θ) = Re(z exp(−2iθ))           for sweep multiplier exp(−iθ)
    score = ⟨f⟩ = Re(z ⟨U²⟩).

Use both recorded plus ports after two sweeps. For a matched reference and input with probabilities p, q, the score is [4(2p−1) − 3(2q−1)]/5. A single calibrated bypass phase z would predict plus probability (1 + score)/2. The separate phase settings in the receipt suffice.

On each three-column launch family form L₂ from the two ports for every reference and input. Write H = (z L₂ + conjugate(z) L₂†)/2. The integer check of leading minors gives

    H_N > .007293 I          H_P < .004169 I

before allowance. The [port error assumption](phase_price.md#accuracy-of-the-two-bounds) of 10⁻⁷ per probability costs less than 3 × 10⁻⁷ per complex entry and 9 × 10⁻⁷ per block in operator norm. Accordingly the N minus P **score gap exceeds .00312**. This is an expectation difference. A single binary answer does not identify the preparation.

## One common branch for a chosen pair

Suppose a Hermitian price K in radians per sweep must satisfy exp(−iK) = U. On each phase θ in [0,2π), let

    Kₐ(θ) = θ + 2π · 1[θ < a],          0 ≤ a ≤ 2π.

Use one cut a for the whole guide. Degenerate lines stay together. Every such Kₐ is nonnegative and has width strictly below 2π on this finite spectrum. Let D(a) be its mean on N minus its mean on P for a fixed pair. Write δ for the corresponding difference in ⟨U²⟩. Averaging uniformly over a gives

    average D(a) = 0
    average D(a) exp(−2ia) = δ/(2i).

Indeed each lifted angle averages to 2π, and its second coefficient is the integral of exp(−2ia) from θ to 2π, or [exp(−2iθ) − 1]/(2i). Weight the cuts instead by 1 ± Re(i z exp(−2ia)). Each weight is nonnegative with uniform mean one. The weighted averages of D are ±Re(z δ)/2. Thus some common cut gives D above .00156 radians per sweep and another below −.00156. The cuts can depend on which pair was chosen. Shifting a generator by a common constant to report excitation above its own lowest line preserves the mean difference.

## Two common generators for every pair together

If larger windings are admitted, choose once for the whole sector

    T±(θ) = π + 800π [1 ± f(θ)]
    K±(θ) = θ + 2π floor((T±(θ) − θ)/(2π) + 1/2).

Both are nonnegative, with |K± − T±| ≤ π on every line. The rounding error in a difference of means is at most 2π. Even the least favourable N minus P difference for K+ exceeds 800π × .00312 − 2π > 1.55 radians per sweep. For K− every difference is below −1.55. Each generator treats an equal sweep phase identically irrespective of preparation.

These are mathematical controls on inference from a common logarithm. They change no registered visit. They need not reproduce measurements within a sweep, the [duration response](companion_shift.md), locality or work delivered to a calibrated receiver. Any such further condition needs a separate check. A change of phase origin can also be compensated by rotating the reference setting.

## Can the price of extending a visit choose the branch?

**Test the premise on the same releases.** Stop independent N_A and P_A copies at counts 0 through 7. Just before each visit, measure the eleven squared electric cuts and, on separate copies, the odd signs of the active exchanges including the writes. The mean for visit j is the sum of mean squared cuts divided by 108 plus π/2 times the sum of active odd probabilities. Use the [local calibration](calibrated.md) and the [same four matchings](companion_shift.md) with no randomization. Sum four means at a time.

| Pre-visit counts | N_A | P_A | Difference in radians per sweep |
|---|---:|---:|---:|
| 0–3 | 13.07356465 | 13.02051968 | +.05304497 |
| 4–7 | 13.65762674 | 13.65651355 | +.00111319 |

For the [duration derivative](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) write U(d) as the ordered product of the four exp(−idHⱼ), where Hⱼ is the visit price. The registered duration is d = 1. Differentiating the product gives

    R = i U† ∂d U(d) at d = 1
      = Σⱼ Vⱼ† Hⱼ Vⱼ,

where Vⱼ is the product of preceding visits in the sweep. The table therefore reads R on each input and on its one-sweep successor. No adjustable duration is needed for these measurements.

If U(d) agreed even to first order with exp(−idK) up to a differentiable common phase, R would equal K plus a scalar. It would commute with U, preserving the difference. Instead the difference drops by more than .05193 radians. Absolute errors of .012 per four-visit sum still leave a drop above .0039. This is a resolution budget for the simulated predictions, including the preparation and calibration.

The [test](test_mass_order.py) also computes the derivative numerically by evaluating the separate analytic contact rotations at d = 1 ± 10⁻⁵ with the incoming copy held fixed for each sweep. The sum of the four generator norms is below 27, using 244 for the maximum squared cut sum and eleven active contacts in total. The product rule bounds the third derivative norm by 27³, so central differencing costs at most 27³ × 10⁻¹⁰/6 before numerical error. The two calculations agree to 10⁻⁶. This checks the derivative interpretation without changing the experimental rule.

Thus this particular derivative fails to supply a fixed generator. Even when the phase lines can be tracked smoothly, adding constant whole turns to their lifted angles leaves their local slopes unchanged. A separate calibration of work or an anchored branch assignment would need its own justification.

The comparison weighs the complete inputs, with localization, field and companion. It allows no inference of the two separate rest energies in MeV. Ordering a particular phase score or choosing a preferred branch by hand does not supply the missing calibration.

## Replay

The [checks](test_mass_order.py) read the deposited delay-two ports directly and exercise both constructions on a finite control with a repeated line. The existence statements for the signed ten follow from the identities above and the integer bounds, without resolving its spectrum.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mass_order" "$p.test_phase_price"
~~~
