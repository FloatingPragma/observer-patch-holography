import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Identities for comparisons round a face. The expansion of the normalized
contrasts, angular moments and the release identity are inputs. See NOTE.md. -/

namespace ReciprocalSeam.Routes
noncomputable section
set_option autoImplicit false

/-- The derivative common to the two endpoint comparisons cancels.
u is inverse range. A different error is allowed on each path. -/
theorem difference (X M u D e r s : ℝ) :
    (e - D*u*(X^2+2*u*X*M) + r) -
    (e - D*u*(X^2+2*u*X*(M-3/4)) + s) =
      -(3/2)*D*u^2*X + (r-s) := by ring

/-- Sum over the six corners, projected onto the source direction.
a,c sum cosine squares and fourth powers. b sums √3 times cosine cubes.
z is the constant removed from each of the two edge coefficients. -/
def inward (D F u a b c z : ℝ) : ℝ :=
  D*F*u/12*(b+2*u*((5/8-2*z)*a-3/4*c))

theorem reading (D F u a b c : ℝ) (h₂ : a=3) (h₃ : b=0) (h₄ : c=9/4) :
    inward D F u a b c 0 =
      F/144*(3/2*D*u^2*a) ∧
    inward D F u a b c 0 = F*D*u^2/32 ∧
    inward D F u a b c (1/8) = -3*inward D F u a b c 0 := by
  rw [h₂, h₃, h₄]
  unfold inward
  constructor
  · ring
  constructor <;> ring

/-- Projection of the six landing counts using v_(j-1) + v_(j+1) = v_j. -/
theorem projection (a b c d e f x y : ℝ) :
    (2*a-f-b)*x + (2*b-a-c)*y + (2*c-b-d)*(y-x) -
    (2*d-c-e)*x - (2*e-d-f)*y - (2*f-e-a)*(y-x) =
    a*x + b*y + c*(y-x) - d*x - e*y - f*(y-x) := by ring

assert_no_sorry difference
assert_no_sorry reading
assert_no_sorry projection
end
end ReciprocalSeam.Routes
