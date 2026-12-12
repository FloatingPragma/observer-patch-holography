import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
Only the finite implications in NOTE.md. The light, clock, entropy,
quadrature, and common static geometry hypotheses are separate.
-/
namespace ReciprocalSeam.Held.Survey
set_option autoImplicit false

/-- Spatial survey on one linear strip. L is the first change of its
proper thickness and u,v those of the two areal radii. Units of 4π/3. -/
theorem frustum (a b L u v : ℝ) :
    (a^2+a*b+b^2)*L + (b-a)*((2*a+b)*u + (a+2*b)*v) -
    3*(b^2*v-a^2*u) = (a^2+a*b+b^2)*(L-(v-u)) := by ring

/-- L and T are fractional changes of optical travel times. T' is
the first radial derivative of T. A clock of log rate p makes proper
radial stretch L+p and areal change R(T+p). -/
theorem light (R L T T' p p' : ℝ) :
    R^2*((L+p)-((T+p)+R*(T'+p'))) =
    R^2*(L-(T+R*T')) + R^3*(-p') := by ring

/-- An arbitrary displacement of the radial labels and a common clock
rescaling both disappear from the optical reading. tR is the change
of optical radius, tR' its derivative. -/
theorem label (R L tR' w' k : ℝ) :
    R^2*((L+w'+k)-(tR'+w'+k)) = R^2*(L-tR') := by ring

/-- u,v are the endpoint volume changes in units of 4π. The changes of
areal radii x,y can be arbitrary. K denotes 8πη. -/
theorem matchCut (a b u v x y K sa sb ea eb : ℝ)
    (inner : a*(sa-ea) = K*(u-a^2*x))
    (outer : b*(sb-eb) = K*(v-b^2*y)) :
    b*sb - a*sa = K*((v-u) - (b^2*y-a^2*x)) + b*eb - a*ea := by
  linear_combination outer - inner

/-- A finite weighted reading with all errors aggregated in err.
The sign convention for g gives a negative value for inward release. -/
theorem inward {I : Type*} [Fintype I] (D K err : ℝ) (light g w : I → ℝ)
    (budget : D = K * (∑ i, w i * (light i + g i)) + err)
    (scale : 0 < K) (weights : ∀ i, 0 ≤ w i) (sign : ∀ i, g i ≤ 0) :
    D - err ≤ K * ∑ i, w i * light i := by
  have h : (∑ i, w i * (light i + g i)) ≤ ∑ i, w i * light i := by
    apply Finset.sum_le_sum
    intro i _
    exact mul_le_mul_of_nonneg_left (by linarith [sign i]) (weights i)
  linarith [mul_le_mul_of_nonneg_left h scale.le]

theorem nullError (a b D ea eb q M : ℝ)
    (inner : 0 ≤ a) (outer : 0 ≤ b)
    (obs : D - (b*eb-a*ea+q) ≤ 0)
    (ha : -M ≤ ea) (hb : eb ≤ M) :
    D-q ≤ (a+b)*M := by
  nlinarith [mul_le_mul_of_nonneg_left ha inner,
    mul_le_mul_of_nonneg_left hb outer]

theorem equalMass (J optical released : ℝ)
    (survey : J = optical + released) (infall : released = -J) :
    optical = 2*J := by linarith

/-- Derivative-free upper bound. Here w includes the squared radius.
An upper bound on O suffices for the sign test. -/
theorem opticalLimit {I : Type*} [Fintype I] (a b M ta tb : ℝ)
    (s t w : I → ℝ) (size : 3 * ∑ i, w i = b^3-a^3)
    (pos : ∀ i, 0 ≤ w i) (ha : 0 ≤ a^3) (hb : 0 ≤ b^3)
    (hs : ∀ i, s i ≤ M) (ht : ∀ i, t i ≤ M)
    (left : ta ≤ M) (right : -M ≤ tb) :
    (∑ i, w i * (s i + 2*t i)) - (b^3*tb-a^3*ta) ≤ 2*b^3*M := by
  have upper : (∑ i, w i * (s i + 2*t i)) ≤ ∑ i, w i * (3*M) := by
    apply Finset.sum_le_sum
    intro i _
    exact mul_le_mul_of_nonneg_left (by linarith [hs i, ht i]) (pos i)
  rw [← Finset.sum_mul] at upper
  linarith [mul_le_mul_of_nonneg_left left ha,
    mul_le_mul_of_nonneg_left right hb, congrArg (fun x : ℝ => x * M) size]

assert_no_sorry opticalLimit
assert_no_sorry frustum
assert_no_sorry light
assert_no_sorry label
assert_no_sorry matchCut
assert_no_sorry inward
assert_no_sorry nullError
assert_no_sorry equalMass
end ReciprocalSeam.Held.Survey
