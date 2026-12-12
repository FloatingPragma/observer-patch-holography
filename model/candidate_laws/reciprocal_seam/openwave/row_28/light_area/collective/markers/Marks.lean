import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The support census is a separate measurement. Calibration and coverage
    are physical hypotheses. -/
namespace MarkedRims

/-- Apply to input differences. Gains may vary by receiver. -/
theorem separate {a b c d p q r s u v w x y z : ℝ}
    (hp : p ≠ 0) (hq : q ≠ 0) (hr : r ≠ 0) (hs : s ≠ 0)
    (h1 : p*a = 0) (h2 : u*a+q*b = 0)
    (h3 : v*a+w*b+r*c = 0) (h4 : x*a+y*b+z*c+s*d = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  have ha := (mul_eq_zero.mp h1).resolve_left hp
  simp only [ha, mul_zero, zero_add] at h2 h3 h4
  have hb := (mul_eq_zero.mp h2).resolve_left hq
  simp only [hb, mul_zero, zero_add] at h3 h4
  have hc := (mul_eq_zero.mp h3).resolve_left hr
  simp only [hc, mul_zero, zero_add] at h4
  exact ⟨ha,hb,hc,(mul_eq_zero.mp h4).resolve_left hs⟩

/-- At cut five the lower bound for red exceeds the upper bound for blue. -/
theorem unequal {a b red blue : ℝ} (hb : 0 < b)
    (r : 8*a + 4*b ≤ red) (u : blue ≤ 8*a + 2*b) :
    blue + 2*b ≤ red ∧ blue < red := by
  constructor <;> linarith only [r, u, hb]

/-- A positive portion of a marked bundle cannot be silent on a complete
    cover with a strictly positive lower bound on the response per area. -/
theorem cannot_drop {area gain response : ℝ} (ha : 0 < area)
    (hg : 0 < gain) (h : gain*area ≤ response) (silent : response = 0) :
    False := by
  exact (ne_of_gt (lt_of_lt_of_le (mul_pos hg ha) h)) silent

assert_no_sorry separate
assert_no_sorry unequal
assert_no_sorry cannot_drop
end MarkedRims

namespace MarkedRims

/-- Choose a source coefficient of largest absolute value m. The
    corresponding normalized reading y may suffer opposite interference
    of at most (1-p)m. Thus the inverse costs at most fifty in sup norm. -/
theorem condition {p m y : ℝ} (hm : 0 ≤ m) (hp : 51/100 ≤ p)
    (h : p*m - (1-p)*m ≤ y) : m ≤ 50*y := by
  linarith only [h, mul_nonneg (sub_nonneg.mpr hp) hm]

assert_no_sorry condition
end MarkedRims
