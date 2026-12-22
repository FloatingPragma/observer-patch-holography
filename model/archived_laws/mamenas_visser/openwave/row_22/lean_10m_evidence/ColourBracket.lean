import Mathlib

namespace OPH.MamenasVisser.ColourBracket

/-- Alternating four independent interventions on a three-coordinate generator
space gives zero. The receiver may return any real vector space. -/
theorem triplet_alternatization {V : Type*} [AddCommGroup V] [Module ℝ V]
    (f : MultilinearMap ℝ (fun _ : Fin 4 => Fin 3 → ℝ) V)
    (x : Fin 4 → Fin 3 → ℝ) : f.alternatization x = 0 := by
  apply AlternatingMap.map_linearDependent
  intro hx
  have h := hx.fintype_card_le_finrank
  simp at h

/-- The result survives arbitrary componentwise service and any linear
readout, including restriction of the action to an invariant encoded space. -/
theorem product_read {I V W : Type*} [AddCommGroup V] [Module ℝ V]
    [AddCommGroup W] [Module ℝ W]
    (f : I → MultilinearMap ℝ (fun _ : Fin 4 => Fin 3 → ℝ) V)
    (x : I → Fin 4 → Fin 3 → ℝ) (read : (I → V) →ₗ[ℝ] W) :
    read (fun i => (f i).alternatization (x i)) = 0 := by
  have h : (fun i => (f i).alternatization (x i)) = 0 :=
    funext fun i => triplet_alternatization (f i) (x i)
  rw [h, map_zero]

#print axioms triplet_alternatization
#print axioms product_read

end OPH.MamenasVisser.ColourBracket
