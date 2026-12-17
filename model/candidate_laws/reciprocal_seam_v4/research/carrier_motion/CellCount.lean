import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Exposure in the nested 1235 return experiment. Rates are conditional
on the initial report of the home marker. -/
namespace ReciprocalSeamV4.CellCount

/-- A single common retention rate cannot exceed any unfiltered rate. -/
theorem max_rate (a q t : ℝ) (ha : 0 ≤ a) (ht : t ≤ 1)
    (keep : q = a * t) : q ≤ a := by
  nlinarith

/-- Two edge reports and one central report. Raw count change equals
the earlier rate. Thinning by their own calibrated exposures instead
gives three common rates. -/
theorem equalize (a b : ℝ) (ha : 0 < a) (hb : a ≤ b) :
    a/(2*a+b) ≤ 1 ∧ a/b ≤ 1 ∧
    (2*a+b) * (a/(2*a+b)) = a ∧
    a + b * (a/b) + a = 3*a := by
  have bpos : 0 < b := by linarith
  have cpos : 0 < 2*a+b := by linarith
  refine ⟨(div_le_iff₀ cpos).2 (by linarith),
    (div_le_iff₀ bpos).2 (by linarith), ?_, ?_⟩
  · field_simp
  · field_simp
    ring

/-- With a separately measured volume u the two material partitions
give different conclusions on the same retained counts. -/
theorem volume (a u : ℝ) (ha : 0 < a) (hu : 0 < u) :
    (4*a-a)/(a/u) = 3*u ∧ (4*a-a)/(a/u) < 4*u := by
  have key : (4*a-a)/(a/u) = 3*u := by
    field_simp
    ring
  exact ⟨key, by linarith⟩

assert_no_sorry max_rate
assert_no_sorry equalize
assert_no_sorry volume
end ReciprocalSeamV4.CellCount
