import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Exterior displacements and the retained charge tag. -/
namespace ReciprocalSeam.DisjointInputs
set_option autoImplicit false

/-- The confined face difference and the test combination obey a closed
recurrence under free evolution. A zero comparison propagates at every wait. -/
theorem invisible (a b : ℕ → ℝ) (a0 : a 0 = 0) (b0 : b 0 = 0)
    (a1 : a 1 = 0) (b1 : b 1 = 0)
    (ra : ∀ n, a (n+2) = 2*a (n+1)-a n-b (n+1)/9)
    (rb : ∀ n, b (n+2) = 4*b (n+1)/3-b n) (n : ℕ) :
    a n = 0 ∧ b n = 0 := by
  suffices h : (a n = 0 ∧ b n = 0) ∧ (a (n+1) = 0 ∧ b (n+1) = 0) from h.1
  induction n with
  | zero => exact ⟨⟨a0,b0⟩,a1,b1⟩
  | succ n ih =>
    refine ⟨ih.2, ?_, ?_⟩
    · rw [ra n, ih.1.1, ih.2.1, ih.2.2]
      ring
    · rw [rb n, ih.1.2, ih.2.2]
      ring

/-- The held word changes a coordinate while retaining the sum. -/
theorem charge_coordinate (x y z tag : ℝ) :
    x-tag+3*y+2*(z+tag/2)=x+3*y+2*z ∧
    (x-tag=x ↔ tag=0) := by
  constructor
  · ring
  · constructor <;> intro h <;> linarith

/-- Subtracting the measured tag's conditional mean removes its coordinate shift. -/
theorem centres (x z u v tag : ℝ) :
    (x-tag)-(u-tag)=x-u ∧ (z+tag/2)-(v+tag/2)=z-v := by
  constructor <;> ring

assert_no_sorry invisible
assert_no_sorry charge_coordinate
assert_no_sorry centres
end ReciprocalSeam.DisjointInputs
