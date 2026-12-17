import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Observer 790 at its second primary contact. The three frequencies come
from local_exchange.py. The independent area test states the required geometric
comparison as a test, with no identification of area with an exchange. -/

namespace ReciprocalSeamV5.LocalExchange

open Real

noncomputable def entropy (a b c : ℝ) : ℝ := -(a * log a + b * log b + c * log c)

noncomputable def gap (a b c : ℝ) : ℝ :=
  a * (log a - log (3/8)) + b * (log b - log (3/8)) + c * (log c - log (1/4))

private theorem odds : log (3/2) = log (3/8) - log (1/4) := by
  rw [← log_div (by norm_num) (by norm_num)]
  norm_num

theorem remainder (a b c : ℝ) (h : a + b + c = 1) :
    entropy a b c - entropy (3/8) (3/8) (1/4) =
    (c - 1/4) * log (3/2) - gap a b c := by
  unfold entropy gap
  rw [odds]
  linear_combination -log (3/8) * h

private theorem lower (p q : ℝ) (hp : 0 ≤ p) (hq : 0 < q) :
    p - q ≤ p * (log p - log q) := by
  rcases hp.eq_or_lt with h | h
  · rw [← h]
    linarith
  have hx := log_le_sub_one_of_pos (div_pos hq h)
  rw [log_div hq.ne' h.ne'] at hx
  have hy := mul_le_mul_of_nonneg_left hx h.le
  rw [mul_sub p (q / p) 1, mul_div_cancel₀ _ h.ne'] at hy
  linarith

theorem gap_nonneg {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h : a + b + c = 1) : 0 ≤ gap a b c := by
  unfold gap
  linarith [lower a (3/8) ha (by norm_num), lower b (3/8) hb (by norm_num),
    lower c (1/4) hc (by norm_num)]

private theorem term (p u : ℝ) (hp : 0 < p) :
    HasDerivAt (fun t : ℝ => (p+t*u)*log (p+t*u)) (u * (log p + 1)) 0 := by
  have h : HasDerivAt (fun t : ℝ => p + t*u) u 0 := by
    convert (hasDerivAt_const (0:ℝ) p).add ((hasDerivAt_id (0:ℝ)).mul_const u) using 1
    simp
  convert h.mul (h.log (by simpa using hp.ne')) using 1
  simp only [zero_mul, add_zero]
  field_simp

/-- Independent of the redistribution between the two unavailable outcomes. -/
theorem first_law (u v w : ℝ) (h : u + v + w = 0) :
    HasDerivAt (fun t : ℝ => entropy (3/8+t*u) (3/8+t*v) (1/4+t*w))
      (w * log (3/2)) 0 := by
  have a := term (3/8) u (by norm_num)
  have b := term (3/8) v (by norm_num)
  have c := term (1/4) w (by norm_num)
  convert ((a.add b).add c).neg using 1
  rw [odds]
  linear_combination (log (3/8) + 1) * h

/-- With swap probability p on available trials, w is their frequency
derivative and p*w is the measured rate derivative per guarded start. -/
theorem independent_area_test (p w η da : ℝ) (hp : 0 < p) :
    w * log (3/2) + η * da = 0 ↔ η * da = -(log (3/2) / p) * (p*w) := by
  rw [neg_mul, ← mul_assoc, div_mul_cancel₀ _ hp.ne']
  constructor <;> intro h <;> linarith

/-- In nats the complementary support is 3,3,2 in the three bins. -/
theorem complement (a b c : ℝ) (h : a + b + c = 1) :
    entropy a b c + ((a+b)*log 3 + c*log 2) = log 8 - gap a b c := by
  have hp : log (1/4) = log 2 - log 8 := by
    rw [← log_div (by norm_num) (by norm_num)]
    norm_num
  unfold entropy gap
  rw [hp, log_div (by norm_num : (3:ℝ) ≠ 0) (by norm_num : (8:ℝ) ≠ 0)]
  linear_combination log 8 * h

/-- The crossing reports enter with no knowledge of the trit's outcome.
There is one single after 5. It arrives either at 6 or via 8 at 9 or 10. -/
theorem crossing {x y z : ℝ} (one : x + y + z = 1) :
    1 + x + (1 + y) + z = 3 := by linarith

/-- bdy is an independently counted mean on the three relative crossings.
The exact gap need not vanish away from the calibrated preparation. -/
theorem boundary_balance {a b c bdy : ℝ} (mass : a+b+c=1) (cut : bdy+c=3) :
    entropy a b c + log (3/2) * (bdy-2) = log 4 - gap a b c := by
  have h4 : log 4 = log 8 - log 2 := by
    rw [← log_div (by norm_num) (by norm_num)]
    norm_num
  rw [h4, log_div (by norm_num : (3:ℝ) ≠ 0) (by norm_num : (2:ℝ) ≠ 0)]
  linear_combination complement a b c mass + (log 3 - log 2) * cut - log 3 * mass

assert_no_sorry crossing
assert_no_sorry boundary_balance
assert_no_sorry complement
assert_no_sorry remainder
assert_no_sorry gap_nonneg
assert_no_sorry first_law
assert_no_sorry independent_area_test

end ReciprocalSeamV5.LocalExchange
