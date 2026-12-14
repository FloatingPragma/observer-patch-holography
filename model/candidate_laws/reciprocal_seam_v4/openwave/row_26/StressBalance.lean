import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Balance on one spatial path. No geometric identification is assumed. -/
namespace ReciprocalSeam.StressBalance

/-- The supplied transport law gives a symmetric local current, the two
momentum balances, and the local trace on both sides of an inactive bond. -/
theorem interior {l r l' r' a c j k : ℝ}
    (left : l' = r + a - c) (right : r' = l + c - a)
    (flow : j = l - a - (r - c)) (force : k = l - a + r - c) :
    l - l' = j ∧ r' - r = j ∧
    -l' - l = -2*a - k ∧ r' + r = k - (-2*c) ∧
    (l+l')/2 - (-2*a+k)/2 = 2*a ∧
    (r+r')/2 - (k-2*c)/2 = 2*c := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- At an active left end only the sign of the momentum changes.
Reflection reverses the momenta and interchanges the two faces. -/
theorem reflecting {q q' p w : ℝ} (start : q = 2*p)
    (stop : q' = q) (force : w = 2*p) :
    q' - (-q) = w - (-2*p) ∧ (q+q')/2 - (w-2*p)/2 = 2*p := by
  constructor <;> linarith

/-- The positive analyser coefficients agree with the contraction.
The sign of v incorporates the local orientation. -/
theorem direction (p x y v : ℝ) :
    (p+x+y) - 2*v*(x-y) + v^2*(x+y-p) =
      (1-v^2)*p + (1-v)^2*x + (1+v)^2*y := by
  ring

theorem null_bounds {p x y : ℝ} (hp : 0 ≤ p) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    0 ≤ (p+x+y) - (x+y-p) ∧ 2*(x-y) ≤ (p+x+y) + (x+y-p) ∧
    -2*(x-y) ≤ (p+x+y) + (x+y-p) := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- The measured changes of the five momenta remove every internal pressure
from the sum. The two wall readings are retained with their half cells. -/
theorem five {dl dm dn do' dp a b c d e f q cost : ℝ}
    (l : dl = a-b) (m : dm = b-c) (n : dn = c-d)
    (o : do' = d-e) (p : dp = e-f)
    (trace : q - ((a+b)+(b+c)+(c+d)+(d+e)+(e+f))/2 = cost) :
    dl+dm+dn+do'+dp = a-f ∧ q = cost + 5*(a+f)/2 + (-2*dl-dm+do'+2*dp) := by
  constructor <;> linarith

/-- For a translating mode symmetry and continuity imply zero longitudinal
pressure in the inferred rest frame. This alone supplies no boost calibration. -/
theorem moving {v q p j d : ℝ} (energy : p = v*q) (momentum : j = v*p)
    (trace : q-j = 2*d) :
    q*j = p^2 ∧ (q+p)*(q-p) = 2*q*d := by
  rw [momentum, energy] at trace
  rw [momentum, energy]
  constructor
  · ring
  · linarith only [congrArg (fun t : ℝ => q*t) trace]

assert_no_sorry interior
assert_no_sorry reflecting
assert_no_sorry direction
assert_no_sorry null_bounds
assert_no_sorry five
assert_no_sorry moving

end ReciprocalSeam.StressBalance
