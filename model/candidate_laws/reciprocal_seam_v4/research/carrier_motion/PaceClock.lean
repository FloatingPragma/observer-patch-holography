import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PaceClock

open Finset

/-- A nonnegative mixture inherits every linear comparison of columns.
This bounds the integer lifts before checking feasibility. -/
theorem ratio_bound {n : ℕ} (p a b : Fin n → ℝ) (r : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hb : ∀ i, a i ≤ r * b i) :
    (∑ i, p i * a i) ≤ r * ∑ i, p i * b i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  calc
    _ ≤ p i * (r * b i) := mul_le_mul_of_nonneg_left (hb i) (hp i)
    _ = _ := by ring

/-- The strict separating function on the earlier delays rules out
any normalized delay distribution annihilating the moments. -/
theorem no_earlier {n m : ℕ} (q : Fin n → ℝ)
    (a : Fin m → Fin n → ℝ) (u : Fin m → ℝ) (e : ℝ)
    (he : 0 < e) (hq : ∀ j, 0 ≤ q j)
    (total : ∑ j, q j = 1)
    (kill : ∀ i, ∑ j, q j * a i j = 0)
    (sep : ∀ j, e ≤ ∑ i, u i * a i j) : False := by
  have mass : e ≤ ∑ j, q j * ∑ i, u i * a i j := by
    calc
      e = (∑ j, q j) * e := by rw [total, one_mul]
      _ = ∑ j, q j * e := Finset.sum_mul _ _ _
      _ ≤ _ := sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (sep j) (hq j))
  have eq : (∑ j, q j * ∑ i, u i * a i j) = 0 := by
    simp only [Finset.mul_sum]
    rw [sum_comm]
    apply sum_eq_zero
    intro i _
    calc
      _ = ∑ j, u i * (q j * a i j) := sum_congr rfl (fun j _ => by ring)
      _ = 0 := by rw [← Finset.mul_sum, kill i, mul_zero]
  exact (not_le.mpr he) (eq ▸ mass)

/-- To obtain a target distribution among accepted hits, compensate the
unequal probability of a second-return hit at each named holder. -/
theorem postselect (p success rate : ℝ) (hs : success ≠ 0) (hr : rate ≠ 0) :
    ((p / success) * rate) * success / rate = p := by field_simp

/-- A common scalar phase cancels on every ordered pair of modes. -/
theorem relative {K : Type*} [Field K] (u v s : K) (hs : s ≠ 0) :
    (s*u)/(s*v) = u/v := by rw [mul_div_mul_left _ _ hs]

assert_no_sorry ratio_bound
assert_no_sorry no_earlier
assert_no_sorry postselect
assert_no_sorry relative

end ReciprocalSeamV4.PaceClock
