import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar parts of the local stationary comparison.
The matched clocks, cone and null convergence remain geometric inputs. -/
namespace ReciprocalSeam.Stationary
set_option autoImplicit false

/-- Along a straight null line let w = n - x. In differentiating
F = u f(x), the terms involving the first derivative g = Df(w) cancel. -/
theorem perspective (u g h : ℝ) (hu : u ≠ 0) :
    2*(g/u) + u*(h/u^2 - 2*g/u^2) = h/u := by
  field_simp
  ring

/-- Consequence of convexity at the central barycentre and one measured
second moment. The variables are the four relative inverse lapse factors. -/
theorem four {a b c d : ℝ} (mean : 4 ≤ a+b+c+d)
    (rate : a^2+b^2+c^2+d^2 ≤ 4) :
    a = 1 ∧ b = 1 ∧ c = 1 ∧ d = 1 := by
  have h : (a-1)^2+(b-1)^2+(c-1)^2+(d-1)^2 ≤ 0 := by
    nlinarith
  have ha := sq_nonneg (a-1)
  have hb := sq_nonneg (b-1)
  have hc := sq_nonneg (c-1)
  have hd := sq_nonneg (d-1)
  have step (x : ℝ) (hx : (x-1)^2 ≤ 0) : x = 1 := by
    nlinarith
  exact ⟨step a (by linarith), step b (by linarith), step c (by linarith),
    step d (by linarith)⟩

theorem scatter {a b c d δ : ℝ} (mean : 4 ≤ a+b+c+d)
    (rate : a^2+b^2+c^2+d^2 ≤ 4*(1+δ)) :
    (a-1)^2+(b-1)^2+(c-1)^2+(d-1)^2 ≤ 4*δ := by
  nlinarith

/-- The other point is the reflection scaled by 1/3 and belongs to
the same tetrahedron. The centre divides that segment in ratio 3 to 1. -/
theorem interior {x reflected : ℝ} (upper : x ≤ 1)
    (other : reflected ≤ 1) (convex : 4 ≤ x + 3*reflected) :
    x = 1 := by linarith

/-- Physical clock interval t in light-distance units. -/
theorem curvature {t rate gap : ℝ} (ht : 0 < t) (clock : rate*t = gap) :
    3 * rate^2 = 3 * gap^2 / t^2 := by
  rw [← clock]
  field_simp

assert_no_sorry perspective
assert_no_sorry four
assert_no_sorry scatter
assert_no_sorry interior
assert_no_sorry curvature
end ReciprocalSeam.Stationary
