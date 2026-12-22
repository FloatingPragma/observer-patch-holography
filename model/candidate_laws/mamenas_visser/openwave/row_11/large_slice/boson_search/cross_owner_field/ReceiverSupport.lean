import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic

namespace OPH.MamenasVisser.CrossOwnerField

open scoped BigOperators

/-- A cold receiver with no off-block coupling and no incident drive remains
cold under every step of the two-step potential recurrence. -/
theorem cold_receiver {E : Type*} [Fintype E]
    (receiver : E → Prop) (K : E → E → ℝ)
    (A J : ℕ → E → ℝ) (h : ℝ)
    (zero : ∀ i, receiver i → A 0 i = 0)
    (one : ∀ i, receiver i → A 1 i = 0)
    (isolated : ∀ i, receiver i → ∀ j, ¬ receiver j → K i j = 0)
    (undriven : ∀ n i, receiver i → J n i = 0)
    (step : ∀ n i, A (n + 2) i =
      2 * A (n + 1) i - A n i + h ^ 2 * (J n i - ∑ j, K i j * A (n + 1) j)) :
    ∀ n i, receiver i → A n i = 0 := by
  classical
  have bounds (n : ℕ) :
      (∀ i, receiver i → A n i = 0) ∧ (∀ i, receiver i → A (n + 1) i = 0) := by
    induction n with
    | zero => exact ⟨zero, one⟩
    | succ n ih =>
      refine ⟨ih.2, ?_⟩
      intro i hi
      have clear : (∑ j, K i j * A (n + 1) j) = 0 := by
        refine Finset.sum_eq_zero fun j _ => ?_
        by_cases hj : receiver j
        · rw [ih.2 j hj, mul_zero]
        · rw [isolated i hi j hj, zero_mul]
      simpa [ih.1 i hi, ih.2 i hi, undriven n i hi, clear] using step n i
  exact fun n => (bounds n).1

/-- If two face meter modes have disjoint local couplings, one shared
face gives a nonzero off-block pairing exactly when it meets both. -/
theorem added_face_pairing (localPairing sourceOverlap pickupOverlap : ℝ)
    (isolated : localPairing = 0) (source : sourceOverlap ≠ 0) (pickup : pickupOverlap ≠ 0) :
    localPairing + pickupOverlap * sourceOverlap ≠ 0 := by
  simpa [isolated] using mul_ne_zero pickup source

end OPH.MamenasVisser.CrossOwnerField
