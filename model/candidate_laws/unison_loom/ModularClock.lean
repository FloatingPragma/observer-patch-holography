import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Arithmetic for the optical interval test in MODULAR_CLOCK.md.
The identification of a written clock with the current's modular
parameter, the chosen winding and the optical labels are hypotheses.
-/
namespace Loom.ModularClock
noncomputable section

-- The endpoint farther from the observations produces the smaller log gap.
theorem log_margin {x y l a : ℝ} (h₁ : a ≤ l) (h₂ : l < x) (h₃ : x < y) :
    Real.log ((y-a)/(x-a)) ≤ Real.log ((y-l)/(x-l)) := by
  apply Real.log_le_log (div_pos (by linarith) (by linarith))
  rw [div_le_div_iff₀ (by linarith : 0 < x-a) (by linarith : 0 < x-l)]
  linarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr h₃.le)]

theorem bound {a l x y r b : ℝ}
    (ha : a ≤ l) (hl : l < x) (h : x < y) (hr : y < r) (hb : r ≤ b) :
    Real.log ((y-a)/(x-a)) + Real.log ((b-x)/(b-y)) ≤
      Real.log ((y-l)/(x-l)) + Real.log ((r-x)/(r-y)) := by
  have rev := log_margin (neg_le_neg hb) (neg_lt_neg hr) (neg_lt_neg h)
  simp only [neg_sub_neg] at rev
  exact add_le_add (log_margin ha hl h) rev

def chart (a b c d x : ℝ) := (a*x+b)/(c*x+d)

theorem difference (a b c d x y : ℝ) (hx : c*x+d ≠ 0) (hy : c*y+d ≠ 0) :
    chart a b c d y - chart a b c d x =
      (a*d-b*c)*(y-x)/((c*x+d)*(c*y+d)) := by
  unfold chart
  rw [div_sub_div _ _ hy hx, mul_comm (c*y+d) (c*x+d)]
  congr 1
  ring

def crossRatio (x y z w : ℝ) := (z-x)*(w-y)/((y-x)*(w-z))

theorem invariant (a b c d x y z w : ℝ)
    (hx : c*x+d ≠ 0) (hy : c*y+d ≠ 0) (hz : c*z+d ≠ 0) (hw : c*w+d ≠ 0)
    (hdet : a*d-b*c ≠ 0) (h₁ : y-x ≠ 0) (h₂ : w-z ≠ 0) :
    crossRatio (chart a b c d x) (chart a b c d y)
      (chart a b c d z) (chart a b c d w) = crossRatio x y z w := by
  unfold crossRatio
  rw [difference _ _ _ _ _ _ hx hz, difference _ _ _ _ _ _ hy hw,
      difference _ _ _ _ _ _ hx hy, difference _ _ _ _ _ _ hz hw]
  field_simp

theorem affine (x d : ℝ) (h : d ≠ 0) :
    crossRatio x (x+d) (x+2*d) (x+3*d) = 4 := by
  unfold crossRatio
  rw [show x+3*d-(x+2*d)=d by ring, show x+d-x=d by ring]
  field_simp
  ring

theorem modular (x q : ℝ) (hx : 0 < x) (hq : 0 < q) (hne : q ≠ 1) :
    crossRatio x (x*q) (x*q^2) (x*q^3) = q + 2 + 1/q ∧ 4 < q + 2 + 1/q := by
  constructor
  · unfold crossRatio
    rw [show x*q-x = x*(q-1) by ring,
        show x*q^3-x*q^2 = x*q^2*(q-1) by ring]
    have gap : q-1 ≠ 0 := sub_ne_zero.mpr hne
    field_simp
    ring
  · field_simp
    nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

-- Centred ordered covariance up to an overall factor at a ratio q of delays.
def kernel (q : ℝ) := -q/(1-q)^2

theorem lag_ratio {q : ℝ} (hq : 0 < q) (hne : q ≠ 1) :
    kernel (q^2) / kernel q = 1/(q+2+1/q) := by
  have gap : 1-q ≠ 0 := sub_ne_zero.mpr (Ne.symm hne)
  have pos : 0 < q+2+1/q := by positivity
  have add : 0 < 1+q := by positivity
  unfold kernel
  rw [show 1-q^2 = (1-q)*(1+q) by ring]
  field_simp
  ring

def pair (g h x y : ℝ) := -(g*h)/(y-x)^2

-- Four distinct optical delays. Unknown factorizable detector gains cancel.
theorem double_ratio {x y z w a b c d : ℝ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0)
    (h₁ : z-x ≠ 0) (h₂ : w-y ≠ 0) (h₃ : y-x ≠ 0) (h₄ : w-z ≠ 0) :
    pair a c x z * pair b d y w / (pair a b x y * pair c d z w) =
      1 / (crossRatio x y z w)^2 := by
  unfold pair crossRatio
  field_simp

-- Normalize the remaining conformal interval at the first send to 1.
-- A calibrated first echo implies twice the comoving separation is at
-- least 1 - a. On the second send at most b remains up to the horizon.
-- A causal reply, even with a hold at the relay, must finish before it.
theorem reply_budget {a b d last : ℝ} (first : 1-a ≤ 2*d)
    (second : 2*d ≤ b-last) (finite : 0 < last) : 1 < a+b := by
  linarith

-- Each certified lower duration removes at least half the interval.
theorem horizon {a b d last : ℝ} (first : 1-a ≤ 2*d)
    (second : 2*d ≤ b-last) (finite : 0 < last)
    (flight : a ≤ 1/2) (gap : b ≤ 1/2) : False := by
  linarith [reply_budget first second finite]

-- An actual return is only an upper bound if the first relay may wait.
-- Both equal observed durations can then fit a small comoving distance.
theorem waiting {a b : ℝ} (a0 : 0 < a) (a1 : a < 1)
    (b0 : 0 < b) (b1 : b < 1) :
    ∃ d : ℝ, 0 < d ∧ 2*d < 1-a ∧ 2*d < b-b*a ∧ 0 < b*a := by
  have hp : 0 < b*(1-a) := mul_pos b0 (by linarith)
  have hq : 0 < (1-b)*(1-a) := mul_pos (by linarith) (by linarith)
  exact ⟨b*(1-a)/4, by linarith, by linarith, by linarith, mul_pos b0 a0⟩

assert_no_sorry reply_budget
assert_no_sorry horizon
assert_no_sorry waiting
assert_no_sorry double_ratio
assert_no_sorry lag_ratio
assert_no_sorry log_margin
assert_no_sorry bound
assert_no_sorry difference
assert_no_sorry invariant
assert_no_sorry affine
assert_no_sorry modular

end
end Loom.ModularClock
