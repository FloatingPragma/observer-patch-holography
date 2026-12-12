import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Spherical diagnostics for an optically measured aperture. The association
    of a screen area with the boundary of a proper ball is a hypothesis. -/
namespace EnclosingSurvey

/-- A first-order compact monopole Q with second moment J, in common units.
    A radius dilation must increase the corrected reading at least linearly
    for J nonnegative. No assumption of uniform density is needed. -/
theorem dilation (a b sa sb Q J : ℝ)
    (ha : 0 < a) (hab : a ≤ b) (hj : 0 ≤ J)
    (inner : 2*a*sa = a^2*Q-J) (outer : 2*b*sb = b^2*Q-J) :
    b*sa ≤ a*sb := by
  have hb := ha.trans_le hab
  have h : 2*a*b*(a*sb-b*sa) = (b^2-a^2)*J := by
    linear_combination a^2 * outer - b^2 * inner
  have h2 : 0 ≤ b^2-a^2 := by nlinarith
  have h3 : 0 ≤ 2*a*b*(a*sb-b*sa) := h.symm ▸ mul_nonneg h2 hj
  have h4 := nonneg_of_mul_nonneg_right h3 (by positivity : 0 < 2*a*b)
  linarith

/-- At a doubling, even the best frozen menu needs a full unit of
    weighted tolerance, when the inner signal is one unit. -/
theorem aperture_gap (a sa sb ea eb : ℝ) (ha : 0 < a)
    (dil : (2*a)*sa ≤ a*sb) (first : 1-ea ≤ sa) (second : sb ≤ 1+eb) :
    1 ≤ 2*ea + eb := by
  have : 2*sa ≤ sb := le_of_mul_le_mul_left (by nlinarith : a*(2*sa) ≤ a*sb) ha
  linarith

/-- Oriented assignment of one merged face. -/
theorem sector_contrast (x y w₀ w₁ w₂ : ℝ)
    (price : ℝ → ℝ)
    (h : ∀ p, price p = (2-p)*w₀ + ((3+p)/2)*(w₁+w₂)) :
    price x - price y = (y-x)*(w₀-(w₁+w₂)/2) := by
  rw [h x, h y]
  ring

/-- From the ratio U of a small proper volume element to the Euclidean
    one. The lapse response additionally needs the radial stress. -/
theorem shell_inversion (U F q v p : ℝ)
    (vol : U^2 * F = 1) (metric : F = 1-2*q)
    (orbit : F*v = q+p) :
    2*U^2*q = U^2-1 ∧ 2*v = U^2-1+2*U^2*p := by
  have hq : 2*U^2*q = U^2-1 := by
    linear_combination -vol + U^2 * metric
  constructor
  · exact hq
  · linear_combination 2*U^2 * orbit - 2*v*vol + hq

/-- S is the flat radius of the measured proper volume. If the
    deficit in squared radius is constant, U=S/R. -/
theorem fixed_area (r S U m d : ℝ)
    (h : S^2 = r^2+d) (vol : r*U=S)
    (metric : U^2*(r-2*m) = r) :
    2*m*(r^2+d) = r*d := by
  have h1 : r^2*U^2 = r^2+d := by
    rw [← mul_pow, vol, h]
  linear_combination (r-2*m)*h1 - r^2*metric

/-- Two radii outside sqrt(d) rule out a nondecreasing mass if the
    same fixed positive area loss is used at both. -/
theorem decrease (a b d x y : ℝ) (ha : 0 < a) (hab : a < b)
    (hd : 0 < d) (hsmall : d < a*b)
    (atA : 2*x*(a^2+d) = a*d) (atB : 2*y*(b^2+d) = b*d) :
    y < x := by
  have eq : (x-y)*(2*(a^2+d)*(b^2+d)) = d*(b-a)*(a*b-d) := by
    linear_combination (b^2+d)*atA - (a^2+d)*atB
  have pos : 0 < (x-y)*(2*(a^2+d)*(b^2+d)) := by
    rw [eq]
    exact mul_pos (mul_pos hd (sub_pos.mpr hab)) (sub_pos.mpr hsmall)
  exact sub_pos.mp (pos_of_mul_pos_left pos (by positivity))

/-- A constant area fraction fixes q=m/r on its interval. For pressure
    ratio w and constant q we have r²Grr/2=wq. -/
theorem flat_orbit (fraction q w v : ℝ)
    (measure : 1-2*q = (1-fraction)^3)
    (pressure : (1-2*q)*v = q + w*q) :
    2*(1-fraction)^3*v = (1+w)*(1-(1-fraction)^3) := by
  rw [← measure]
  linarith

end EnclosingSurvey
