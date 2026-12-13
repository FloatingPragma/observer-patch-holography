# What can the two holders measure about work?

**Two local correlations give the entire change of the proposed field and exchange energy during one visit.** Across four visits and two preparations they reproduce the [full-field calculation](../joint_field/ENERGY.md) to within 9 × 10⁻¹⁵ in the numerical replay. Even the sign can be wrong if the holders multiply separate averages.

[Calculation](work.py) · [Predictions](work.json) · [Tests](test_work.py) · [Finite algebra in Lean](Work.lean) · [Can this be a stored price?](WINDOW.md)

This result concerns the [experimental joint action](../joint_field/ACTION.md). The [registered tree release](../../SPEC.md) remains unchanged. Use Level 1, seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and archive SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. This supplies the chart. Preparations, coherent controls and measurements below are simulated follow-ups.

## One comparison at a time

Holder 10 visits 11, 13, 11, 13. Count aligned records from the release. Stop fresh copies before and after the selected visit. Each pair compares the lower's occupancy on its outer holder and the signed sum of the incident face readings at that contact. No observation interrupts the moving copy. Use the same strict preparation and erased control as the [reference experiment](../joint_field/energy.json).

Take the electric coordinate E, flux Φ, incidence C, face area matrix A and ℓ = h C A⁻¹ Φ with h = 1/3. Write sym(X,Y) = (XY+YX)/2, summed on repeated vector coordinates. The price on this visit is

    H = χ [EᵀE + ΦᵀA⁻¹Φ − sym(E,ℓ)] + g(I−S).

Here χ = 1/108, g = π/4, S is the current full exchange with its signed write. The electric exponential keeps χ EᵀE + g(I−S) fixed. Let P(u) be the active tip projector pulled back along that exponential, b the active unit link, J = 3, and

    p = P(1) − P(0),      D = ∫₀¹ [P(u) − P(0)] du.

The [two shears](../joint_field/ACTION.md) give, at the end of the electric stage and then the visit,

    E* = E + J b p,        Φ* = Φ − h Cᵀ(E + J b D),
    ℓ* = h C A⁻¹ Φ*,       E′ = E* + ℓ*,       Φ′ = Φ*.

The last shear leaves S unchanged. The final electric square minus the mixed term becomes E*ᵀE* **plus** sym(E*,ℓ*). Polarizing each flux square gives a change of −sym(E + J b D, ℓ* + ℓ) in the magnetic part. Cancelling the preserved electric generator leaves

    Δ⟨H⟩ = χ J [⟨sym(p−D, ℓ*ᵦ)⟩ − ⟨sym(D, ℓᵦ)⟩].

This identity needs no factorization of matter and field. It holds on the common domain of the displayed quadratic forms. [Work.lean](Work.lean) checks the noncommutative cancellation, polarization and branch identity given the electrical conservation and contracted flux change. The field representation, domain and detector availability remain physical assumptions.

## How to measure a correlation

Supply calibrated reversible two-word rotations R(u) with generator [[−d,−g],[−g,d]] in centre, tip order, where d = (yᵦ + 3/2)/36 and yᵦ = Eᵦ − J P. Leave the inactive branch alone. The integration variable is a setting of this auxiliary experiment. It adds no ticks to the measured flight.

* At entry use Pᵤ = R(u)† P R(u) and integrate Pᵤ−P against the incident ℓᵦ.
* At exit undo the known final magnetic shear on the stopped copy. In this frame p−D is the integral of P−P₋ᵤ. Pair it with ℓ*ᵦ. The omitted common electric phase commutes with the rotated projector in both comparisons.
* For each setting rotate, record the terminal yes or no, undo the auxiliary rotation, then measure the signed field L on both branches. Count even the failures. With an unconditional L on a separate copy,

      2 sym(Pᵤ,L) = L + Pᵤ L Pᵤ − (I−Pᵤ)L(I−Pᵤ).

The last two terms are the unnormalized field sums for yes and no. [Independent tests](test_work.py) integrate matrix exponentials with noncommuting field and detuning, and deliberately omit the inverse rotation as a control.

## What this settles

At the third visit the strict launch gives incoming .00164349 and outgoing .00095355 in the price units above. The change is **−.00068994**. The product of separate averages gives **+.00003656**. Erasure changes the correlated result to −.00321878. The replay compares oscillator cutoffs 6 and 8 and evaluates the local averages without using the reference change as input. The residual against the reference is numerical agreement at the tested truncation. It is neither an instrument resolution nor a bound on all omitted modes.

When the contact changes, the definition of the price adds g⟨S_old−S_new⟩ on the same stopped preparation. Account for this separately. The local difference formula gives a way to observe work. It does not identify a reservoir or derive a single conserved energy for the switched operation. The [next test](WINDOW.md) rules out a specific family of such reservoirs.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.work" --mounted
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/Work.lean)
~~~

Omit `--mounted` to use the deposited chart alone.
