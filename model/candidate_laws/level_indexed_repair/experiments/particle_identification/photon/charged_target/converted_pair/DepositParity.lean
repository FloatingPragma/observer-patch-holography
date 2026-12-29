import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Charges are integers in units of e/3. A calibrated phase is measured in
turns. At 3/2 exposure its value in half turns is k mod 2. At unit exposure
its value in thirds of a turn is k mod 3. No exposure is supplied by a date. -/

namespace DepositParity

/-- A unit change across the two receipts requires different increments. -/
theorem different {a b : ℤ} (h : a + b = 3 ∨ a + b = -3) : a % 2 ≠ b % 2 := by
  omega

/-- A composable residue determined only by electric charge on the full
third lattice vanishes on integer charges. The unknown coefficient is the
response to one positive third. -/
theorem ternary_whole (n gain : ℤ) : ((3*n)*gain) % 3 = 0 := by
  rw [mul_assoc]
  omega

/-- Even a nonlinear lookup respecting three additions of the same charge
increment cannot distinguish their sum from the uncharged reference. -/
theorem three_copies (f : ℤ → ℤ) (a : ℤ) (zero : f 0 % 3 = 0)
    (two : f (a+a) % 3 = (f a + f a) % 3)
    (three : f (a+a+a) % 3 = (f (a+a) + f a) % 3) :
    f (a+a+a) % 3 = f 0 % 3 := by
  omega

/-- Charge gap in thirds, for either sign of the unit and any common input. -/
theorem charge_gap (a : ℤ) {s : ℤ} (h : s = 3 ∨ s = -3) :
    1 ≤ |2 * a - s| := by
  rw [le_abs]
  omega

/-- The two circular readings agree with the unit reference exactly for odd
integer charges, including charges of magnitude three and above. -/
theorem two_exposures (k : ℤ) :
    (k % 2 = 1 ∧ k % 3 = 0) ↔ k % 6 = 3 := by
  omega

theorem bounded_unit {k : ℤ} (small : -9 < k ∧ k < 9) :
    (k % 2 = 1 ∧ k % 3 = 0) ↔ k = 3 ∨ k = -3 := by
  omega

/-- A common reading near two ideal phases bounds their separation even
if the two error intervals are represented on different whole turns. -/
private theorem separated {x a b r s gap : ℝ}
    (left : |x - a| ≤ r) (right : |x - b| ≤ s)
    (dist : gap ≤ a - b ∨ gap ≤ b - a) (budget : r + s < gap) : False := by
  have ha := abs_le.mp left
  have hb := abs_le.mp right
  rcases dist with h | h <;> linarith

/-- Error radii include preparation, calibration, reference and readout.
At 3/2 exposure the ideal phases are an integer and a half integer. -/
theorem half_gap (m n : ℤ) {x r s : ℝ}
    (left : |x - m| ≤ r) (right : |x - (n + (1:ℝ)/2)| ≤ s)
    (budget : r + s < 1/2) : False := by
  apply separated left right _ budget
  by_cases h : m ≤ n
  · have hh : (m : ℝ) ≤ n := by exact_mod_cast h
    right
    linarith
  · have hh : (n : ℝ) + 1 ≤ m := by exact_mod_cast (show n + 1 ≤ m by omega)
    left
    linarith

/-- At one exposure compare a whole turn with either sign of one third. -/
theorem third_gap (m n : ℤ) {x r s : ℝ}
    (left : |x - m| ≤ r) (right : |x - (n:ℝ)/3| ≤ s) (fractional : n % 3 ≠ 0)
    (budget : r + s < 1/3) : False := by
  apply separated left right _ budget
  have branches : n + 1 ≤ 3*m ∨ 3*m + 1 ≤ n := by omega
  rcases branches with h | h
  · have hh : (n : ℝ) + 1 ≤ 3*m := by exact_mod_cast h
    left
    linarith
  · have hh : 3*(m : ℝ) + 1 ≤ n := by exact_mod_cast h
    right
    linarith

end DepositParity
