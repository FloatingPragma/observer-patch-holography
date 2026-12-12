import Mathlib.Data.Real.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Scalar implications for the response of an integer mask.
The area and both sums must use the same unit of counting. -/
namespace IntegralArea

/-- After shifting every height by the integer nearest the mean,
`Y` is their signed sum and `Q` the sum of their squares.
Only the displayed gap at six uses discreteness of `Q`. -/
theorem six {h Y Q J : ℝ}
    (area : 49 < h) (mass : |Y| ≤ Q) (centre : 2 * |Y| ≤ h)
    (lo : 5 < J) (hi : J < 6) (response : h * (Q - J) = Y ^ 2)
    (gap : Q ≤ 5 ∨ Q = 6 ∨ 7 ≤ Q) : Q = 6 := by
  have hp : 0 < h := by linarith
  have aq := abs_nonneg Y
  have qp := aq.trans mass
  have cap : 2 * Y ^ 2 ≤ h * Q := by
    nlinarith only [sq_abs Y, mul_le_mul centre mass aq hp.le]
  have short : Q ≤ 2 * J := by
    apply le_of_mul_le_mul_left _ hp
    nlinarith only [cap, response]
  rcases gap with small | eq | large
  · have neg := mul_neg_of_pos_of_neg hp (sub_neg.mpr (small.trans_lt lo))
    exact (neg.not_ge (response.symm ▸ sq_nonneg Y)).elim
  · exact eq
  · have yy : Y ^ 2 ≤ Q ^ 2 := by
      nlinarith only [sq_abs Y, mul_le_mul mass mass aq qp]
    have bound := mul_nonneg (sub_nonneg.mpr large)
      (show 0 ≤ h - 7 - Q by linarith)
    have lower : 7 * h - 49 ≤ h * J := by
      nlinarith only [response, yy, bound]
    nlinarith only [lower, area, mul_lt_mul_of_pos_left hi hp]

/-- Matching the reference response bounds the candidate area from above. -/
theorem comparison {h W Y J : ℝ} (pos : 0 < W)
    (mass : |Y| ≤ 6) (response : h * (6 - J) = Y ^ 2)
    (reference : W * (6 - J) = 36) :
    36 * h = Y ^ 2 * W ∧ h ≤ W := by
  have eq : 36 * h = Y ^ 2 * W := by
    nlinarith only [congrArg (fun x => x * h) reference,
      congrArg (fun x => x * W) response]
  have yy : Y ^ 2 ≤ 36 := by
    nlinarith only [sq_abs Y, mul_le_mul mass mass (abs_nonneg Y)
      (show (0 : ℝ) ≤ 6 by norm_num)]
  exact ⟨eq, by nlinarith only [eq, mul_le_mul_of_nonneg_right yy pos.le]⟩

/-- The unsigned sum is a nonzero multiple of three if the reference
count lacks a factor of nine. -/
theorem choices {h W y : ℕ} (positive : 0 < h) (bound : y ≤ 6)
    (matchArea : 36 * h = y ^ 2 * W) (reference : ¬ 9 ∣ W) :
    y = 3 ∨ y = 6 := by
  interval_cases y <;> norm_num at matchArea ⊢ <;> omega

/-- Take `y = |Y|` in counting units. The sum and sum of squares
have the same parity, since each integer and its square do. -/
theorem rigidity {h W y : ℕ} (positive : 0 < h) (bound : y ≤ 6)
    (matchArea : 36 * h = y ^ 2 * W) (reference : ¬ 9 ∣ W)
    (parity : y % 2 = 6 % 2) : y = 6 ∧ h = W := by
  have options := choices positive bound matchArea reference
  have eq : y = 6 := by omega
  rw [eq] at matchArea
  exact ⟨eq, by norm_num at matchArea; omega⟩

/-- The complete scalar test with a signed integer sum. -/
theorem signed {h W Q : ℕ} {Y : ℤ} {J : ℝ}
    (area : 49 < h) (mass : Y.natAbs ≤ Q) (centre : 2 * Y.natAbs ≤ h)
    (parity : Y % 2 = (Q : ℤ) % 2)
    (lo : 5 < J) (hi : J < 6) (response : h * ((Q : ℝ) - J) = (Y : ℝ) ^ 2)
    (reference : W * (6 - J) = 36) (count : ¬ 9 ∣ W) :
    Q = 6 ∧ (Y = -6 ∨ Y = 6) ∧ h = W := by
  have gap : Q ≤ 5 ∨ Q = 6 ∨ 7 ≤ Q := by omega
  have magnitude : |(Y : ℝ)| = (Y.natAbs : ℝ) := by
    rw [← Int.cast_abs, Int.abs_eq_natAbs, Int.cast_natCast]
  have size : |(Y : ℝ)| ≤ Q := by rw [magnitude]; exact_mod_cast mass
  have sixQ : (Q : ℝ) = 6 := six (by exact_mod_cast area) size
    (by rw [magnitude]; exact_mod_cast centre) lo hi response (by exact_mod_cast gap)
  rw [sixQ] at size response
  have q : Q = 6 := by exact_mod_cast sixQ
  have wp : 0 < W := by omega
  have eq := (comparison (by exact_mod_cast wp) size response reference).1
  rw [← sq_abs (Y : ℝ), magnitude] at eq
  have arithmetic : 36 * h = Y.natAbs ^ 2 * W := by exact_mod_cast eq
  have result := rigidity (by omega) (by omega) arithmetic count (by omega)
  omega

assert_no_sorry six
assert_no_sorry comparison
assert_no_sorry choices
assert_no_sorry rigidity
assert_no_sorry signed
end IntegralArea
