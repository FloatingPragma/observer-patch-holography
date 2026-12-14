import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A binary report with one or two possible partner answers, stratified by
the first colour. The log counts are record costs. No geometric premise. -/

namespace ReciprocalSeam.ContactWords

open Real

noncomputable def h (x : ℝ) : ℝ := -x * log x

theorem tangent {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) :
    h x ≤ -x * log y + y - x := by
  rcases hx.eq_or_lt with rfl | hp
  · simp [h, hy.le]
  have hn := mul_le_mul_of_nonneg_left
    (log_le_sub_one_of_pos (div_pos hy hp)) hp.le
  rw [log_div hy.ne' hp.ne', mul_sub, mul_sub, mul_div_cancel₀ _ hp.ne'] at hn
  unfold h
  linarith

/-- The exact number of slots in this stratum is three. -/
theorem completion {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    h a + h b + b * log 2 ≤ -(a+b) * log (1/9) + 1/3 - (a+b) := by
  have u := tangent ha (show (0:ℝ) < 1/9 by norm_num)
  have v := tangent hb (show (0:ℝ) < 2*(1/9) by norm_num)
  rw [log_mul (by norm_num) (by norm_num)] at v
  linarith

theorem saturation :
    h (1/9) + h (2/9) + 2/9 * log 2 = -(1/3) * log (1/9) := by
  unfold h
  rw [show (2:ℝ)/9 = 2*(1/9) by ring, log_mul (by norm_num) (by norm_num)]
  ring

theorem slope {f : ℝ → ℝ} {v : ℝ} (hf : HasDerivAt f v 0) (hp : 0 < f 0) :
    HasDerivAt (fun t => h (f t)) (-(log (f 0) + 1) * v) 0 := by
  have hv := hf.neg.mul (hf.log hp.ne')
  convert hv using 1
  change _ = -v * log (f 0) + -(f 0) * (v / f 0)
  rw [neg_mul (f 0), mul_div_cancel₀ _ hp.ne']
  ring

/-- Before summation, the normalization term from one first-colour bin
must be retained. Only the total mass of all three bins is fixed. -/
theorem bulk_derivative {a b : ℝ → ℝ} {u v : ℝ}
    (da : HasDerivAt a u 0) (db : HasDerivAt b v 0)
    (ha : a 0 = 1/9) (hb : b 0 = 2/9) :
    HasDerivAt (fun t => h (a t) + h (b t))
      (-(log (1/9) + 1)*(u+v) - log 2*v) 0 := by
  have k := (slope da (by rw [ha]; norm_num)).add (slope db (by rw [hb]; norm_num))
  rw [ha, hb, show (2:ℝ)/9 = 2*(1/9) by ring, log_mul (by norm_num) (by norm_num)] at k
  convert k using 1
  ring

/-- The shift in the measured capacity has the opposite sign to the
bulk slope. The phase contrast and the odds test use separate copies. -/
theorem calibration {change odd phase : ℝ}
    (transfer : 4 * change = 1 + odd)
    (pulse : 6 * phase = 3 * odd - 1) :
    log 2 * (change - 1/3) = log 2 * (odd - 1/3) / 4 ∧
    log 2 * ((1-change) - 2/3) = -log 2 * phase / 2 := by
  have h : change = 1/3 + phase/2 := by linarith
  have t : change = (1+odd)/4 := by linarith
  constructor
  · rw [t]; ring
  · rw [h]; ring

/-- Given the local bit and angular slopes, all colour variations pass
the first-variation test for the angular instrument. -/
theorem angular_balance {p q s left first second : ℝ}
    (bulk : s = log 2 * (p + q) / 4)
    (a : left = -3 * p) (b : first = -3 * q / 2) (c : second = -3 * q / 2) :
    s + log 2 / 12 * (left + first + second) = 0 := by
  rw [bulk, a, b, c]
  ring

/-- Independent proper-area LOSS slopes at matched volumes. Keep both
stationarity errors when transferring the ordinary calibration. -/
theorem area_ratio_error {η u v eu ev : ℝ} (pos : 0 < η)
    (cal : |log 2 / 30 - η*u| ≤ eu)
    (held : |log 2 / 6 - η*v| ≤ ev) :
    η * |v - 5*u| ≤ ev + 5*eu := by
  rw [← abs_of_pos pos, ← abs_mul]
  rcases abs_le.mp cal with ⟨ca, cb⟩
  rcases abs_le.mp held with ⟨ha, hb⟩
  apply abs_le.mpr
  constructor <;> linarith

theorem area_ratio {η u v : ℝ} (pos : 0 < η)
    (cal : η*u = log 2 / 30) (held : η*v = log 2 / 6) :
    v = 5*u := by
  apply mul_left_cancel₀ pos.ne'
  linarith

assert_no_sorry angular_balance
assert_no_sorry area_ratio_error
assert_no_sorry area_ratio
assert_no_sorry completion
assert_no_sorry saturation
assert_no_sorry bulk_derivative
assert_no_sorry calibration

end ReciprocalSeam.ContactWords
