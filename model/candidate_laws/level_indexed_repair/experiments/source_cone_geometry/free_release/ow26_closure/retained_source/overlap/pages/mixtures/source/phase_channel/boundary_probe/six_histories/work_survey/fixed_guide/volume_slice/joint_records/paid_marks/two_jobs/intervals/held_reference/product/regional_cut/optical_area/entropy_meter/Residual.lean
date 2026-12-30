import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ThreeSpecimenBoundary

/-- x is the signed correlation. Mixing a fraction ε of product sends it
to (1−ε)x. For a cubic area with derivative u + v*x + w*x², the
initial change in the generalized entropy takes this form. s = atanh x. -/
def residual (u v w x s : ℝ) : ℝ := x * s - x * (u + v*x + w*x^2)

/-- If a common bound covers the four measured references, its value is at
least the signed combination on the right. For f = atanh(1/4),
g = atanh(3/4), the lower bound is (3/80) ln (189/125) nats. -/
theorem four_references (u v w f g M : ℝ)
    (ap : |residual u v w (1/4) f| ≤ M)
    (am : |residual u v w (-1/4) (-f)| ≤ M)
    (bp : |residual u v w (3/4) g| ≤ M)
    (bm : |residual u v w (-3/4) (-g)| ≤ M) :
    (3/40 : ℝ) * (g - 3*f) ≤ M := by
  have lap := (abs_le.mp ap).1
  have lam := (abs_le.mp am).1
  have ubp := (abs_le.mp bp).2
  have ubm := (abs_le.mp bm).2
  unfold residual at lap lam ubp ubm
  linarith

assert_no_sorry four_references

end OPH.ThreeSpecimenBoundary
