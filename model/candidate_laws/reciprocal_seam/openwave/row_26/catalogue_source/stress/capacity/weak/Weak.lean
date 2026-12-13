import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Scalar gains and the curvature obstruction after Gaussian integration. -/
namespace ReciprocalSeam.CatalogueSource.Weak
set_option autoImplicit false

theorem work (p q : ℝ) :
    (25/2448)*(-(q-p)+(q+p)) = (25/1224)*p := by ring

theorem blank (s d m : ℝ) (hs : 0 < s) (hd : 0 < d) :
    5*s/2*(m/(2*s))=5*m/4 ∧
    -5*s^2/4*(-m/s^2)=5*m/4 ∧
    -5*s^2/(2*d^2)*(-d^2*m/(2*s^2))=5*m/4 := by
  constructor
  · field_simp
    ring
  constructor
  · field_simp
  · field_simp
    ring

/-- N is the squared score norm, L its squared derivative norm times s.
The two conditional expectations enter with bounds from Gaussian shifts. -/
theorem curvature (N L M B : ℝ) (hN : 0 < N)
    (variance : N-M ≤ (L+B)/2)
    (means : 2046*M ≤ N)
    (slopes : 1023*B ≤ N + M*341) :
    (997/1000)*N < -N+L := by
  linarith

theorem pilot (information fisher scaledWork a b : ℝ)
    (f : |fisher-scaledWork| ≤ a) (g : |information-fisher| ≤ b) :
    |information-scaledWork| ≤ a+b := by
  apply abs_le.mpr
  have hf := abs_le.mp f
  have hg := abs_le.mp g
  constructor <;> linarith

assert_no_sorry work
assert_no_sorry blank
assert_no_sorry curvature
assert_no_sorry pilot
end ReciprocalSeam.CatalogueSource.Weak
