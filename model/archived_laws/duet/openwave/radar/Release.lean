import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A two-rate preparation and a held return measurement

The moment model assumes a fixed mixture of two rates a,b for the first
three readings. For the return test each branch has reversal probability
k times the squared rate. Given the reversal the next ready chance is z*h
for the signed writer, or z times the same branch rate for the blank price
control. The finite algebra below assumes those branch factors. The Duet
instrument, meaning of its ticks and validity of the preparation must be
checked separately. The last comparison concerns joint probabilities.
-/

namespace OPH.Duet.Release

noncomputable section

def mix (w x y : ℝ) : ℝ := w * x + (1 - w) * y

def moment (w a b : ℝ) (n : ℕ) : ℝ := mix w (a ^ n) (b ^ n)

def variance (w a b : ℝ) : ℝ :=
  moment w a b 2 - (moment w a b 1)^2

def rateSum (w a b : ℝ) : ℝ :=
  (moment w a b 3 - moment w a b 1 * moment w a b 2) / variance w a b

def rateProduct (w a b : ℝ) : ℝ :=
  rateSum w a b * moment w a b 1 - moment w a b 2

variable {w a b h x k z : ℝ}

theorem mass (w a b : ℝ) : moment w a b 0 = 1 := by
  unfold moment mix
  ring

theorem spread (w a b : ℝ) :
    variance w a b = w * (1 - w) * (a - b)^2 := by
  unfold variance moment mix
  ring

theorem spread_pos (hw : 0 < w) (hw' : w < 1) (ne : a ≠ b) :
    0 < variance w a b := by
  rw [spread]
  exact mul_pos (mul_pos hw (sub_pos.mpr hw')) (sq_pos_of_ne_zero (sub_ne_zero.mpr ne))

theorem cross_moment (w a b : ℝ) :
    moment w a b 3 - moment w a b 1 * moment w a b 2 =
      (a + b) * variance w a b := by
  unfold variance moment mix
  ring

/-- The sum and product identify the two rates up to permutation. -/
theorem recover (hw : 0 < w) (hw' : w < 1) (ne : a ≠ b) :
    rateSum w a b = a + b ∧ rateProduct w a b = a * b := by
  have hs : rateSum w a b = a + b := by
    unfold rateSum
    rw [cross_moment, mul_div_cancel_right₀ _ (spread_pos hw hw' ne).ne']
  refine ⟨hs, ?_⟩
  unfold rateProduct
  rw [hs]
  unfold moment mix
  ring

theorem signed_product (h : ℝ) (hx : 0 < x) :
    (h * x) * (h / x) = h^2 := by
  calc
    _ = h * (h / x * x) := by ring
    _ = _ := by rw [div_mul_cancel₀ _ hx.ne', sq]

/-- The first return alone sees only the second moment. -/
theorem reversal (w a b k : ℝ) :
    mix w (k * a^2) (k * b^2) = k * moment w a b 2 := by
  unfold moment mix
  ring

theorem signed_joint (w a b k z h : ℝ) :
    mix w (k * a^2 * (z * h)) (k * b^2 * (z * h)) =
      k * z * h * moment w a b 2 := by
  unfold moment mix
  ring

theorem blank_joint (w a b k z : ℝ) :
    mix w (k * a^2 * (z * a)) (k * b^2 * (z * b)) =
      k * z * moment w a b 3 := by
  unfold moment mix
  ring

theorem fair_gap (product : a * b = h^2) :
    moment (1/2) a b 3 - h * moment (1/2) a b 2 =
      (a + b - 2*h) * ((a + b)^2 + h * (a + b) - h^2) / 2 := by
  unfold moment mix
  calc
    _ = (a + b - 2*h) * ((a + b)^2 + h * (a + b) - h^2) / 2 +
        (h^2 - a * b) * (3 * (a + b) - 2*h) / 2 := by ring
    _ = _ := by rw [product, sub_self, zero_mul, zero_div, add_zero]

theorem fair_gap_pos (ha : 0 < a) (hb : 0 < b) (hh : 0 < h)
    (product : a * b = h^2) (ne : a ≠ b) :
    h * moment (1/2) a b 2 < moment (1/2) a b 3 := by
  have diff : 0 < (a - b)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr ne)
  have hs : 0 < a + b - 2 * h := by
    by_contra! low
    have hp := mul_nonpos_of_nonpos_of_nonneg low
      (show 0 ≤ a + b + 2 * h by linarith)
    nlinarith only [hp, product, diff]
  have other : 0 < (a + b)^2 + h * (a + b) - h^2 := by
    nlinarith only [product, sq_pos_of_pos hh, mul_pos hh (add_pos ha hb), diff]
  rw [← sub_pos, fair_gap product]
  exact div_pos (mul_pos hs other) (by norm_num)

/-- The extra ready answer separates the two models at equal branch
weights whenever the signed rates are distinct. -/
theorem distinguish (hh : 0 < h) (hx : 0 < x) (hk : 0 < k) (hz : 0 < z)
    (writerA : a = h * x) (writerB : b = h / x) (ne : a ≠ b) :
    mix (1/2) (k * a^2 * (z * h)) (k * b^2 * (z * h)) <
      mix (1/2) (k * a^2 * (z * a)) (k * b^2 * (z * b)) := by
  subst a b
  rw [signed_joint, blank_joint, mul_assoc (k * z) h]
  exact mul_lt_mul_of_pos_left
    (fair_gap_pos (mul_pos hh hx) (div_pos hh hx) hh (signed_product h hx) ne)
    (mul_pos hk hz)

assert_no_sorry mass
assert_no_sorry spread
assert_no_sorry spread_pos
assert_no_sorry cross_moment
assert_no_sorry recover
assert_no_sorry signed_product
assert_no_sorry reversal
assert_no_sorry signed_joint
assert_no_sorry blank_joint
assert_no_sorry fair_gap
assert_no_sorry fair_gap_pos
assert_no_sorry distinguish

end
end OPH.Duet.Release
