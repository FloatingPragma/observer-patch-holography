import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith

/-!
The local radar comparison in GEOMETRY.md. The interpretation as proper
time, the spatial ruler and a common cone are hypotheses.
-/
namespace OPH.FolioRadar
noncomputable section
/-- Necessary when the local cone has the stated metric. a is q²,
s the one-way cross term, l the spatial quadratic form, and h the
half-sum of the two coordinate durations. -/
theorem radar (a s l h : ℝ) (ha : 0 < a)
    (f : a*(h+s/a)^2 - 2*s*(h+s/a) = l) :
    a*(a*h^2-l) = s^2 := by
  have t : a*(s/a) = s := mul_div_cancel₀ _ ha.ne'
  linear_combination a*f - (a*(s/a)-s+2*a*h)*t

private theorem same_sign (x y m : ℝ) (h : 0 < m)
    (hx : m ≤ x^2) (hy : m ≤ y^2) (p : 0 ≤ x*y) :
    4*m ≤ (x+y)^2 := by
  have hh : m*m ≤ x^2*y^2 := mul_le_mul hx hy h.le (sq_nonneg _)
  have q : m ≤ x*y := by
    by_contra! hp
    nlinarith [mul_pos (sub_pos.mpr hp) (add_pos_of_pos_of_nonneg h p)]
  nlinarith

/-- x,y,x-y are projections on three horizontal unit directions
sixty degrees apart (signs immaterial). z is one tilted direction.
All four squared projections agree to e with one unknown excess r. -/
theorem four_bound (x y z r e : ℝ) (he : 0 ≤ e)
    (hx : r-e ≤ x^2) (hy : r-e ≤ y^2) (hd : r-e ≤ (x-y)^2)
    (ux : x^2 ≤ r+e) (uy : y^2 ≤ r+e) (ud : (x-y)^2 ≤ r+e) (uz : z^2 ≤ r+e) :
    3*r ≤ 5*e ∧ 3*x^2 ≤ 8*e ∧ 3*y^2 ≤ 8*e ∧ 3*z^2 ≤ 8*e := by
  have bound : 3*r ≤ 5*e := by
    by_cases h : 0 < r-e
    · by_cases g : 0 ≤ x*(-y)
      · have q := same_sign x (-y) (r-e) h hx (by nlinarith) g
        nlinarith
      by_cases k : 0 ≤ y*(x-y)
      · have q := same_sign y (x-y) (r-e) h hy hd k
        nlinarith
      have j : 0 ≤ x*(y-x) := by nlinarith [sq_nonneg (x-y)]
      have q := same_sign x (y-x) (r-e) h hx (by nlinarith) j
      nlinarith
    · linarith
  exact ⟨bound, by linarith, by linarith, by linarith⟩

end
end OPH.FolioRadar
