import EventAlgebra.FiniteProbeInstrumentSelection

/-!
# One path receipt selects the projective update

**What is read.** A detector with the sharp effect `P` clicks on an input `ρ` with nonzero
weight, and the output recorded after that click is `bornWeight ρ P • P`.

**What is assumed.** `P` is an event of rank one, `P = a • vecMulVec ψ (star ψ)`. The update
`Φ` of the click has a Kraus form whose effect is `P` (`HasKrausFormWithEffect`): the same
instrument acts on every input.

**What follows.** The update of every input `X` is the projective one, `Φ X = P * X * P`
(`one_receipt_selects_update`). One input with a positive weight and one recorded output fix
the instrument on all inputs.
-/

set_option autoImplicit false

namespace EventAlgebra.PathReceiptUpdate

open Matrix EventAlgebra OPH.QFT
open OPH.Dynamics (CMat)

/-- For a rank-one event `P` and an update `Φ` with a Kraus form of effect `P`, one input `ρ` of
nonzero weight whose recorded output is `bornWeight ρ P • P` gives `Φ X = P * X * P` for every
input `X`. -/
theorem one_receipt_selects_update {n : ℕ} {Φ : CMat n →ₗ[ℂ] CMat n}
    {P ρ : CMat n} {a : ℂ} {ψ : Fin n → ℂ}
    (projective : IsEvent P) (rankOne : P = a • vecMulVec ψ (star ψ))
    (instrument : HasKrausFormWithEffect Φ P)
    (observedWeight : bornWeight ρ P ≠ 0)
    (observedOutput : Φ ρ = bornWeight ρ P • P) (X : CMat n) :
    Φ X = P * X * P := by
  obtain ⟨m, K, hΦ, hK⟩ := instrument
  have support (j : Fin m) := kraus_eq_mul_event projective hK j
  have restrict (Y : CMat n) : Φ Y = Φ (P * Y * P) := by
    rw [hΦ, hΦ]
    apply Finset.sum_congr rfl
    intro j _
    conv_lhs => rw [support j]
    rw [conjTranspose_mul, projective.1.eq]
    simp only [mul_assoc]
  have sandwich (Y : CMat n) : P * Y * P = bornWeight Y P • P := by
    rw [rankOne]
    exact scaled_pure_sandwich a ψ Y
  have factor (Y : CMat n) : Φ Y = bornWeight Y P • Φ P := by
    calc
      Φ Y = Φ (P * Y * P) := restrict Y
      _ = bornWeight Y P • Φ P := by rw [sandwich, map_smul]
  have fixed : Φ P = P :=
    smul_right_injective (CMat n) observedWeight ((factor ρ).symm.trans observedOutput)
  rw [factor X, fixed, sandwich X]

#print axioms one_receipt_selects_update

end EventAlgebra.PathReceiptUpdate
