import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.CommonTag

/-- A fixed meter diagonal in both calibrated simple-spectrum clock
bases has equal labels whenever all cross-basis readings are nonzero. -/
theorem full_overlap_forces_constant {ι κ : Type*} [Nonempty κ]
    (a : ι → ℂ) (b : κ → ℂ) (overlap : ι → κ → ℂ)
    (nonzero : ∀ i j, overlap i j ≠ 0)
    (compatibility : ∀ i j, a i * overlap i j = b j * overlap i j) :
    ∀ i i', a i = a i' := by
  intro i i'
  let j : κ := Classical.choice inferInstance
  have h := mul_right_cancel₀ (nonzero i j) (compatibility i j)
  have h' := mul_right_cancel₀ (nonzero i' j) (compatibility i' j)
  exact h.trans h'.symm

end OPH.MamenasVisser.CommonTag
