import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Finite identities for the dynamic release and optical comparisons.
The curvature and boundary inputs are derived in NOTE.md at linear order.
All letters such as V₂ and A₂ denote numbers reported at the same event. -/
namespace ReciprocalSeam.Disk.Shell
set_option autoImplicit false

/-- Y is the integrated inward signal −8πR²a. The fixed-label
coordinate signal X needs the second variation of the moving area.
The pressure trace P can be large. The rim term is R ∮ G_nn. -/
theorem release (X Y A₂ V₂ F₂ K P rim r e₁ e₂ e₃ e₄ : ℝ)
    (ricci : X - 2*V₂ = K + P + e₁)
    (survey : 2*V₂ - r*A₂ = F₂ + e₂)
    (ward : F₂ = rim - P + e₃)
    (bearing : Y = X - r*A₂ + e₄) :
    Y = K + rim + e₁ + e₂ + e₃ + e₄ := by
  linear_combination ricci + survey + ward + bearing

/-- eta*K is normalized using the blank entropy calibration.
The same unknown second moment cancels even if it changes at every age. -/
theorem twoSurveys (a b sa sb ea eb eta K J Y rim err : ℝ)
    (inner : 2*a*(sa-ea) = a^2*(eta*K)-J)
    (outer : 2*b*(sb-eb) = b^2*(eta*K)-J)
    (shell : Y = K + rim + err) :
    (b^2-a^2)*(eta*Y) = 2*(b*sb-a*sa) + 2*(a*ea-b*eb)
       + (b^2-a^2)*eta*(rim+err) := by
  linear_combination inner - outer + (b^2-a^2)*eta*shell

/-- Two opposite radial boosts remove unknown radial flux from the
pressure reading while their difference measures that flux. -/
theorem tilted (k p f plus minus : ℝ)
    (h : plus = 4*k+3*p+f) (j : minus = 4*k+3*p-f) :
    plus+minus-8*k = 6*p ∧ plus-minus = 2*f := by
  constructor <;> linarith

/-- A positive lower bound after all residuals suffices for attraction. -/
theorem attraction (q gain area a M error : ℝ)
    (record : gain*(-area*a) = q+error)
    (lower : -M ≤ error) (margin : M < q)
    (pos : 0 < gain) (sphere : 0 < area) : a < 0 := by
  by_contra! hn
  linarith [mul_nonneg pos.le (mul_nonneg sphere.le hn)]

/-- A radial derivative of the source need not be small. These are
the two received bearing shifts after integration by parts. -/
theorem bend (left right edge₁ edge₂ odd even : ℝ)
    (depart : left = edge₁+even+odd)
    (arrive : right = edge₂+even-odd) :
    left+right = edge₁+edge₂+2*even := by linarith

assert_no_sorry release
assert_no_sorry twoSurveys
assert_no_sorry tilted
assert_no_sorry attraction
assert_no_sorry bend
end ReciprocalSeam.Disk.Shell
