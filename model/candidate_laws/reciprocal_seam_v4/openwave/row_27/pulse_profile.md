# A balanced total still changes the local readings

**At every finite even gap from eight visits onward, a first exchange that preserves the total score leaves at least one of two mirrored pairs with unequal local readings.** Compare 288 with 480 and 291 with 483, just before the second launch. Initially both differences vanish. The result applies to expected frequencies. It supplies no uniform lower bound on the resolution required.

[Pulse and detector](material_clock.py) · [Balanced settings](pulse_balance.py) · [All-gap certificate](test_pulse_profile.py) · [Local score](../row_26/stress_balance.md)

## 2a · The comparison and the first return

Use the [six-holder guide](../row_26/six_radii.md), release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a calculated follow-up on the fixed exterior. Index 288–291–290–481–483–480 from 0. Start with A on 12,34 then B on 01,23,45. Count continuing records including waits. Subtract the common electric contribution.

Use the [weak central preparation](../row_26/central_record.md) I/729 + tD at t = 0 and 1/128. D = −J/6 on the six marker words, with J reversing the list. Quote slopes per unit t. At count zero observers 288 and 291 independently apply a fair signed phase ±π/6 on the marker with probabilities a,b respectively and otherwise do nothing. At count seven they both make the [weak read](material_clock.py). Pool all signs, blanks and outcomes. Each read independently erases a fraction h of its local off-diagonals, with the **same** 0 < h ≤ 1 at both sites. Require a,b ≥ 0 and at least one nonzero.

Stop fresh copies at the designated second launch before any new pulse. For each adjacent odd rate p use the shared four-basis comparison p = 1−2 Pr(equal). End scores are twice the adjacent rate. Interior scores are the active rate plus twice the idle rate after an isolated active turn on that triple. The instruments and matched copies are supplied. These are ordered A-origin scores q.

Already at count eight the change in the slope at 483 is

    Δq₄ = −(1−√3/2)(10a+12b)/768.

The preceding B layer serves three disjoint pairs. Only sites 2 through 5 can affect this terminal comparison, so it cannot depend on the pooled reads at 0,1. The coefficient test checks both single pulses with neither, either and both complete erasures. At longer gaps this locality shortcut no longer suffices.

## 1 · Exact obstruction at every even gap

Write Xⱼ for the two unit entries connecting j to 5−j and its reverse. The pooled launches add (1−√3/2)(aX₀+bX₁)/6 to D. Propagate Xⱼ for seven counts to Yⱼ. For any matrix Y let C₀,C₁ completely dephase sites 0,1. Set

    Lⱼ = (C₀ + C₁ − 2I)Yⱼ,       Nⱼ = (C₀−I)(C₁−I)Yⱼ.

The two reads add hLⱼ+h²Nⱼ to Yⱼ. The [score calculation](pulse_balance.py) gives their changes to total Q in units of 1/128 per Yⱼ,

    j = 0      −146h + 100h²
    j = 1        17h −  22h².

Untouched D is stationary, and its dephasing at seven adds only mirror terms X₀,X₁ at separations five and three. Those are invisible to the total measured on consecutive triples. Launch changes alone also have zero total and [transport preserves it](../row_26/source_transport.md). Exact balance therefore forces

    (a,b) proportional to (17−22h, 146−100h).

For h = 1/14 this gives a:b = 1:9. For h > 17/22 there is no allowed nonzero solution.

The matchings commute with reflection. D, the two mirror terms and the Yⱼ are reflection invariant. Thus only the read changes to the launched terms can affect a mirrored difference. Substituting the forced ratio and removing a common nonzero factor gives three coefficient matrices

    W₀ = 17L₀ + 146L₁
    W₁ = 17N₀ − 22L₀ + 146N₁ − 100L₁
    W₂ = −22N₀ − 100N₁.

For gap 8+2k propagate each by (BA)ᵏB. Evaluate q₀−q₅ and q₁−q₄ on the three propagated matrices to obtain two rows of three real dyadic coefficients. To restore reflection symmetry both rows must annihilate (1,h,h²). Their cross product r would then satisfy

    r₁² − r₀r₂ = 0.

This includes dependent rows, where r vanishes. Otherwise the cross product must be proportional to the putative null vector.

### Why an integer check covers real detector strengths

Only the coefficients enter the last equality. **No value of h is reduced modulo a prime.** If a real solution existed, the displayed dyadic number would be exactly zero, hence zero after reducing its numerators and inverting its powers of two modulo any odd prime.

The [test](test_pulse_profile.py) multiplies integer pairs for real and imaginary parts modulo 13. After 28 sweeps the three propagated coefficient matrices return exactly to their starting residues. In order from k = 0 the 28 residues of r₁²−r₀r₂ are

    3, 8, 11, 10, 6, 2, 8     repeated four times.

None vanishes. A separate check modulo 11 returns after 60 sweeps and finds at least one nonzero obstruction among the three pairings of mirrored differences, including q₂−q₃. The periods concern modular arithmetic only.

## 2b · Scope

The timing protocol may still transmit information and preserve the total. Its pooled source has a changed spatial profile at each subsequent even launch. A clock comparison assuming the original profile must account for this disturbance. The proof concerns the specified pulses and common independent weak reads. It makes no claim about different instruments, feedback, unequal strengths or a geometric lapse.

From the repository root run

~~~sh
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_27/test_pulse_profile.py
~~~
