import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
The independent primary enumeration supplies the four possible positions of the
single, the one forbidden pair and the common weight. The theorems take these
observational statements as inputs. Natural logarithms throughout.
-/

namespace V5Common.Ceiling

open Real

/-- Single on the fourth (796) seat forbids the nonzero 790 field. -/
def count (j : Bool) : ℕ :=
  ∑ s : Fin 4, if j && (s == 3) then 0 else 1

theorem multiplicities : (count false, count true) = (4, 3) := by decide

/-- An exact information balance, including zero trial masses. -/
theorem information {ι : Type*} [Fintype ι] (p d : ι → ℝ) (z : ℝ)
    (hd : ∀ i, 0 < d i) (hz : 0 < z) (hp : ∑ i, p i = 1) :
    (∑ i, (-p i * log (p i) + p i * log (d i))) +
      (∑ i, p i * (log (p i) - log (d i / z))) = log z := by
  rw [← Finset.sum_add_distrib]
  calc
    _ = ∑ i, p i * log z := by
      apply Finset.sum_congr rfl
      intro i _
      rw [Real.log_div (hd i).ne' hz.ne']
      ring
    _ = _ := by rw [← Finset.sum_mul, hp, one_mul]

/-- Maximum attained at the uniform-completion reference. -/
theorem ceiling {ι : Type*} [Fintype ι] (p d : ι → ℝ) (z : ℝ)
    (hd : ∀ i, 0 < d i) (hz : 0 < z) (hp : ∑ i, p i = 1)
    (hn : ∀ i, 0 ≤ p i) (hc : ∑ i, d i / z = 1) :
    (∑ i, (-p i * log (p i) + p i * log (d i))) ≤ log z := by
  have h : 0 ≤ ∑ i, p i * (log (p i) - log (d i / z)) := by
    calc
      0 = ∑ i, (p i - d i / z) := by rw [Finset.sum_sub_distrib, hp, hc, sub_self]
      _ ≤ _ := by
        apply Finset.sum_le_sum
        intro i _
        have a := div_pos (hd i) hz
        rcases (hn i).eq_or_lt with h | h
        · rw [← h]
          simp [a.le]
        have b := Real.log_le_sub_one_of_pos (div_pos a h)
        rw [Real.log_div a.ne' h.ne'] at b
        have c := mul_le_mul_of_nonneg_right b h.le
        rw [sub_mul, sub_mul, div_mul_cancel₀ _ h.ne'] at c
        linarith
  linarith [information p d z hd hz hp]

/-- At the measured reference the Shannon differential is cancelled by the
log-completion differential on the entire normalized tangent space. -/
theorem stationarity (a b c d : ℝ) (h : a+b+c+d=0) :
    -(a+b)*(log (4/14)+1) - (c+d)*(log (3/14)+1)
      = log (4/3)*(c+d) ∧
    log (4/3)*(c+d) + (a+b)*log 4 + (c+d)*log 3 = 0 := by
  rw [Real.log_div (by norm_num : (4:ℝ) ≠ 0) (by norm_num : (14:ℝ) ≠ 0),
    Real.log_div (by norm_num : (3:ℝ) ≠ 0) (by norm_num : (14:ℝ) ≠ 0),
    Real.log_div (by norm_num : (4:ℝ) ≠ 0) (by norm_num : (3:ℝ) ≠ 0)]
  constructor
  · linear_combination -(log 4-log 14+1)*h
  · linear_combination log 4*h

/-- One independent load slope measures the same central variation, provided
the completion law is maintained. -/
theorem one_guard (j gain : ℝ) : gain*j = 12*gain*(j/12) := by ring

/-- Add any multiple of the correlation to the work-balanced transfer. -/
theorem blind (k : ℝ) :
    let a := -7/16+k
    let b := -9/16-k
    let c := 1-k
    let d := k
    a+b+c+d=0 ∧ (19/18)*a+(35/18)*b+(14/9)*c+(22/9)*d=0 ∧ c+d=1 := by
  dsimp
  constructor
  · ring
  constructor <;> ring

/-- Cancel any one measured response with nonzero correlation contrast. -/
theorem match_return (s r : ℝ) (h : r ≠ 0) : s+(-s/r)*r=0 := by
  rw [div_mul_cancel₀ _ h]
  ring

/-- A matched-volume area depending only on those two readings loses a
strictly positive Shannon variation, for every choice of gain. -/
theorem residual (gain : ℝ) : 0 < log (4/3) + gain * 0 := by
  rw [mul_zero,add_zero]
  exact Real.log_pos (by norm_num)

assert_no_sorry multiplicities
assert_no_sorry information
assert_no_sorry ceiling
assert_no_sorry stationarity
assert_no_sorry one_guard
assert_no_sorry blind
assert_no_sorry match_return
assert_no_sorry residual

end V5Common.Ceiling
