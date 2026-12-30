import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

namespace OpticalSpectralOverlap

/-- The positive-mass part of a positive Hermitian spectral matrix has no
cross response if the reference has zero diagonal weight there. The real and
imaginary components of its cross term are independent quadratures. -/
theorem zero_cross {a b u v : ℝ} (ha : a = 0) (h : u^2 + v^2 ≤ a*b) :
    u = 0 ∧ v = 0 := by
  subst a
  constructor <;> nlinarith [sq_nonneg u, sq_nonneg v]

/-- At the chosen x, a and b are the two calibrated static auto-responses,
s the contribution to b from strictly positive squared masses, and u+iv the
full cross response. After zero_cross this is the massless block's cross
term. Its positive-semidefinite determinant gives the hypothesis h. -/
theorem positive_fraction_bound {a b s u v : ℝ} (ha : 0 < a) (hb : 0 < b)
    (h : u^2 + v^2 ≤ a * (b-s)) :
    s/b ≤ 1-(u^2+v^2)/(a*b) := by
  have bound := div_le_div_of_nonneg_right h (mul_nonneg ha.le hb.le)
  have change : (a * (b - s)) / (a * b) = 1 - s / b := by
    field_simp
  rw [change] at bound
  linarith

theorem saturated {a b s u v : ℝ} (ha : 0 < a) (hs : 0 ≤ s)
    (h : u^2+v^2 ≤ a*(b-s)) (hfull : u^2+v^2 = a*b) : s=0 := by
  by_contra different
  have strict : 0 < s := lt_of_le_of_ne hs (Ne.symm different)
  nlinarith [mul_pos ha strict]

end OpticalSpectralOverlap
