import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Radial Maxwell work on equally spaced optical intervals.
    The sine-hyperbolic recurrence and the identification of the
    measurements with reciprocal work are hypotheses. -/

namespace OPH.RadialWork

theorem four_samples (a b c d k s : ℝ)
    (f : a + c = 2*k*b) (g : b + d = 2*k*c) :
    (s*a*b + s*b*c)*(s*b*c + s*c*d) = 4*k^2*(s*b*c)^2 := by
  rw [show s*a*b + s*b*c = s*b*(a+c) by ring, f,
      show s*b*c + s*c*d = s*c*(b+d) by ring, g]
  ring

theorem fourth (k d : ℝ)
    (h : (9+15)*(15+23) = 4*k^2*15^2)
    (i : (15+23)*(23+d) = 4*k^2*23^2) :
    d = 2507/75 := by
  linarith

theorem no_fourth (k : ℝ) (hk : 1 ≤ k)
    (i : ((15 : ℝ)+23)*(23+29) = 4*k^2*23^2) : False := by
  nlinarith

theorem allowance (a b c k : ℝ)
    (hc : 0 ≤ c) (hk : 1 ≤ k)
    (pa : a ≤ 15*(103/100)) (pb : 23*(97/100) ≤ b)
    (pc : c ≤ 29*(103/100))
    (h : (a+b)*(b+c) = 4*k^2*b^2) : False := by
  have hb : 0 < b := by linarith
  have ha' : a+b ≤ (1+15*103/(23*97))*b := by linarith
  have hc' : b+c ≤ (1+29*103/(23*97))*b := by linarith
  have h1 := mul_le_mul ha' hc' (by linarith) (by linarith)
  have h2 : 4*b^2 ≤ 4*k^2*b^2 :=
    mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg b)
  nlinarith [sq_pos_of_pos hb]

assert_no_sorry four_samples
assert_no_sorry fourth
assert_no_sorry no_fourth
assert_no_sorry allowance
end OPH.RadialWork
