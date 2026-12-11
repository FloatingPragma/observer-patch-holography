# Which information does a neighbouring observer recover?

Let A, B and C carry the three colours of the normalized antisymmetric tensor ε. They can equally well be the three two-owner pair codes. In each pair the normalized map J|a⟩ = Σᵢⱼ εₐᵢⱼ|ij⟩/√2 embeds the three logical levels isometrically. Under a common U(3) turn, (U ⊗ U)J = J (det U) U*. For SU(3) this is the conjugate fundamental representation. Contracting the three missing colours with ε leaves the same normalized antisymmetric tensor across the three surviving pair codes. The unheralded reduced pair-code input is I/27. [Exact isometries, both heralds and all eight colour generators](measure.py)

## Classical and coherent comparisons

In a common basis all six permutations of three different outcomes occur equally often. Two readings determine the third. Given only one, two possibilities remain. The coherent comparison instead erases C, preserves the distant A and allows an arbitrary quantum channel R from B to BC. It then measures return to the original joint singlet. The input on AB is P₋/3, where P₋ = (I − swap)/2 projects onto the rank-three antisymmetric subspace.

For every completely positive trace-preserving R, the input obeys ρ_AB ≤ I_AB/3. Positivity gives

```text
p = ⟨ε|(id ⊗ R)(ρ_AB)|ε⟩
  ≤ tr[ρ_BC R(I_B)] / 3
  ≤ tr[R(I_B)] / 9 = 1/3.
```

Here ρ_BC = P₋/3 and tr R(I_B) = 3. The recovery R(X) = P₋(X ⊗ I)P₋ preserves trace because tr_C P₋ = I_B. It yields the positive normalized output (I ⊗ P₋)(P₋ ⊗ I)(I ⊗ P₋)/3. The joint singlet is its eigenvector with eigenvalue ⅓. The distance of this output from the pure singlet in half the trace norm is ⅔. For any other recovery the singlet test alone lower-bounds this distance by ⅔. This certifies optimality in the entire class of local channels. The program also constructs the integer Choi objective and verifies its largest eigenvalue by the polynomial X² = 4X.

Completely dephasing ε in the common basis gives the same six classical permutations. Projecting the dephased ensemble on the coherent singlet gives ⅙. A repeated-colour word can give zero. On the prepared coherent record, phase-preserving recovery from one neighbouring holder is limited even though the second classical record suffices to recover a missing basis label exactly. [Calculated pointer returns](readings.json)

## The bounded modular reading

Use the binary pointer for singlet versus other and calibrate it by the unheralded source, for which these two probabilities are 1/27 and 26/27. Its bounded modular score is K(x) = −ln p_ref(x), with oscillation ln 26. For a binary pointer the total variation bound is exact,

```text
|Δ⟨K⟩| = |p_original − p_recovered| · ln 26 = (2/3) ln 26.
```

With the complete unheralded 27-level reference the modular generator is (ln 27) I, so the same two preparations have zero difference on that reading. Both calibrations use the same material input. The choice of observer algebra is part of the claimed measurement. The binary score is in nats.

The published finite collar theorem assumes an identified collar energy variation bounded in absolute value by C_C η for that collar model and bounded observable class. With a calibrated proper radius ℓ, its stress bound is 15 C_C η/(8π²ℓ⁴). Full recovery then gives zero remainder. The source paper distinguishes that remainder from the material energy stored in a seam. Here the finite probability bound is saturated for an explicitly calibrated binary detector. No map from its log-odds, the collar proper-radius construction, or its stress calibration to released electric breakup work is supplied by this comparison. Shared colour readings agree at joined and separated addresses while the independently measured work changes. [Published modular-anomaly source and its bounded-source theorem](../../../../../../cosmology/oph_dark_matter_paper.tex) · [Lean hypotheses and implications](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean)
