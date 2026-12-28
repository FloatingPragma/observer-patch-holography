import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.NormNum

namespace OPH.ConfinementReader

/-- A signed empirical record distribution has zero response to all fixed
local readers exactly when every observed pattern has signed count zero. -/
theorem histogram {W : Type*} (words : Finset W) (count : W → ℝ) :
    (∀ read : W → ℝ, ∑ w ∈ words, count w * read w = 0) ↔
      ∀ w ∈ words, count w = 0 := by
  classical
  constructor
  · intro all w hw
    simpa [mul_ite, hw] using all (fun v => if v = w then 1 else 0)
  · intro zero read
    exact Finset.sum_eq_zero fun w hw => by rw [zero w hw, zero_mul]

/-- In an eight-arm comparison that cancels on the local work meter,
the remaining signed errors are bounded by the sum of the arm bounds. -/
theorem resolution (error : Fin 8 → ℝ) (ε : ℝ) (bound : ∀ i, |error i| ≤ ε) :
    |∑ i, error i| ≤ 8 * ε := by
  calc
    |∑ i, error i| ≤ ∑ i, |error i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i : Fin 8, ε := Finset.sum_le_sum fun i _ => bound i
    _ = 8 * ε := by simp

end OPH.ConfinementReader
