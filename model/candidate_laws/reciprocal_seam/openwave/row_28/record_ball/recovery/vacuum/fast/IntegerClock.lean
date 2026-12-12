import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace OPH.Clock

/-- No two positive integer durations on the same affine clock realize the two exact gaps. -/
theorem two_gaps (m n : ℕ) (hm : 0 < m) (a : ℝ)
    (first : Real.log 2 = (m : ℝ) * a)
    (second : Real.log (8/7) = (n : ℝ) * a) : False := by
  have h : Real.log ((2 : ℝ)^n * 7^m) = Real.log ((8 : ℝ)^m) := by
    rw [Real.log_div (by norm_num) (by norm_num)] at second
    rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow,
        Real.log_pow]
    linear_combination (n : ℝ) * first - (m : ℝ) * second
  have eq : (2:ℕ)^n * 7^m = 8^m := by
    have eqReal := Real.log_injOn_pos (show (2:ℝ)^n * 7^m ∈ Set.Ioi (0:ℝ) from
      Set.mem_Ioi.mpr (by positivity))
      (show (8:ℝ)^m ∈ Set.Ioi (0:ℝ) from Set.mem_Ioi.mpr (by positivity)) h
    exact_mod_cast eqReal
  have divides : 7 ∣ (8:ℕ)^m := by
    rw [← eq]
    exact dvd_mul_of_dvd_right (dvd_pow_self 7 hm.ne') _
  have impossible := (show Nat.Prime 7 by decide).dvd_of_dvd_pow divides
  norm_num at impossible

assert_no_sorry two_gaps

end OPH.Clock
