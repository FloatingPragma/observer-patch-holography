import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A stationary gradient on a fixed chart, compared between two coherent histories.
    The index t labels the same sequence of c4 electric factors in both histories. -/

namespace OPH.ReciprocalSeam.Coincidence

open Finset

variable {X E T : Type*} [Fintype X] [Fintype E] [Fintype T]

/-- The real action difference when both histories see the same static field. -/
theorem mixed_square (a b f : E → ℝ) :
    (∑ e, ((a e + f e)^2 - (b e + f e)^2 - (a e)^2 + (b e)^2)) =
    2 * ∑ e, f e * (a e - b e) := by
  rw [Finset.mul_sum]
  exact sum_congr rfl fun e _ => by ring

/-- Oriented divergence D and the gradient it defines. -/
theorem gradient_pairing (D : X → E → ℝ) (p : X → ℝ) (z : E → ℝ) :
    (∑ e, (∑ x, D x e * p x) * z e) =
    ∑ x, p x * ∑ e, D x e * z e := by
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  refine sum_congr rfl fun x _ => ?_
  rw [Finset.mul_sum]
  exact sum_congr rfl fun e _ => by ring

/-- A closed wave carries no gradient phase, including in mixtures with other waves. -/
theorem closed_mark (D : X → E → ℝ) (p : X → ℝ) (z : E → ℝ)
    (closed : ∀ x, ∑ e, D x e * z e = 0) :
    (∑ e, (∑ x, D x e * p x) * z e) = 0 := by
  rw [gradient_pairing]
  exact sum_eq_zero fun x _ => by rw [closed x, mul_zero]

/-- Only differences of integrated owner charges can affect interference. -/
theorem action_identity (D : X → E → ℝ) (p : X → ℝ) (a b : T → E → ℝ) :
    (∑ t, ∑ e,
      ((a t e + ∑ x, D x e * p x)^2 -
       (b t e + ∑ x, D x e * p x)^2 - (a t e)^2 + (b t e)^2)) =
    2 * ∑ x, p x * ∑ t, ∑ e, D x e * (a t e - b t e) := by
  simp_rw [mixed_square, gradient_pairing]
  rw [← Finset.mul_sum, Finset.sum_comm]
  congr 1
  exact sum_congr rfl fun x _ => (Finset.mul_sum ..).symm

theorem equal_residence (D : X → E → ℝ) (p : X → ℝ) (a b : T → E → ℝ)
    (same : ∀ x, ∑ t, ∑ e, D x e * (a t e - b t e) = 0) :
    (∑ t, ∑ e,
      ((a t e + ∑ x, D x e * p x)^2 -
       (b t e + ∑ x, D x e * p x)^2 - (a t e)^2 + (b t e)^2)) = 0 := by
  rw [action_identity]
  simp [same]

/-- A common marked wave factors out of an unresolved bank of coherent readings. -/
theorem unresolved {J : Type*} [Fintype J] (w z : J → ℂ) (mark : ℂ) :
    (∑ j, w j * (mark * z j)) = mark * ∑ j, w j * z j := by
  rw [Finset.mul_sum]
  exact sum_congr rfl fun j _ => by ring

/-- Compare the two-mark reading with the two separate readings, allowing
    arbitrary unmarked response and without dividing by a visibility. -/
theorem coincidence (z early late : ℂ) :
    (early * late * z) * z = (early * z) * (late * z) := by
  ring

/-- A strictly positive attenuation preserves the orientation of a phase hand. -/
theorem positive_attenuation (u v : ℝ) (hu : 0 < u) (hv : 0 < v) (z w : ℂ) :
    ∃ r : ℝ, 0 < r ∧ (u * z) * star (v * w) = r * (z * star w) := by
  refine ⟨u * v, mul_pos hu hv, ?_⟩
  simp [star_mul]
  ring

assert_no_sorry mixed_square
assert_no_sorry gradient_pairing
assert_no_sorry closed_mark
assert_no_sorry action_identity
assert_no_sorry equal_residence
assert_no_sorry unresolved
assert_no_sorry coincidence
assert_no_sorry positive_attenuation

end OPH.ReciprocalSeam.Coincidence
