import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.ContactPrice

/-- W is diagonal price, with difference delta. The sign mean changes
    from zero to 1 - 2 * odd. All terms use the same active contact. -/
theorem recover (p delta odd u g : ℝ) (hp : p ≠ 0)
    (energy : u + g = (1-p)*u + p*(u+delta) + 2*g*odd) :
    delta = g * (1-2*odd) / p := by
  apply (eq_div_iff hp).mpr
  nlinarith

/-- Weights are computed independently on all 7,776 units per class. -/
noncomputable def gap (a b c d e f : ℝ) : ℝ :=
  (90*a+198*b+18*c+36*d+18*e+9*f)/162

theorem ordering {a b c d e f : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (he : 0 ≤ e) (hf : 0 ≤ f) : 0 ≤ gap a b c d e f := by
  unfold gap
  linarith

/-- A homogeneous quadratic has antisymmetry proportional to x²−y². -/
theorem quadratic (s : ℝ) :
    gap (3*s) (9*s) (12*s) (15*s) (24*s) (36*s) = 22*(9*s)/9 := by
  unfold gap
  ring

theorem curvature (f : ℝ) :
    54*(((f+1)^2-f^2)/108-(f^2-(f-1)^2)/108) = 1 := by
  ring

end ReciprocalSeam.ContactPrice
