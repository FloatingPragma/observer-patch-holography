import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One signed second moment fixes a whole family of later comparisons. -/
set_option autoImplicit false
namespace LoopReceiver

def mix (p x y : ℝ) := p*x+(1-p)*y

/-- Subtracting the mean square at equal odds isolates the correlation. -/
theorem split (v p x y : ℝ) :
    (v + mix p ((x+y)^2) ((x-y)^2)) - (v+x^2+y^2) = 4*x*y*(p-1/2) := by
  unfold mix
  ring

/-- Apply this both to a modular reading and to a held material histogram. -/
theorem predict (v p x y a b r : ℝ)
    (nonzero : 4*x*y ≠ 0)
    (reading : r = v + mix p ((x+y)^2) ((x-y)^2)) :
    mix p a b - (a+b)/2 = (r-(v+x^2+y^2))/(4*x*y)*(a-b) := by
  rw [reading, split]
  rw [mul_div_cancel_left₀ _ nonzero]
  unfold mix
  ring

/-- The two source phases must both enter a corner to change its contrast. -/
theorem corners {I : Type*} [Fintype I] (v f a b : I → ℝ) :
    (∑ i, v i * f i * Real.cos (a i + b i)) -
    (∑ i, v i * f i * Real.cos (a i - b i)) =
    ∑ i, v i * f i * (-2 * Real.sin (a i) * Real.sin (b i)) := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [Real.cos_add, Real.cos_sub]
  ring

/-- A linear field can convey the background with no change to a tagged signal. -/
theorem mark {V : Type*} [AddCommGroup V] (e : V → V)
    (linear : ∀ a b, e (a+b) = e a + e b) (s m : V) :
    e (s+m)-e s = e m := by
  rw [linear, add_sub_cancel_left]

assert_no_sorry split
assert_no_sorry predict
assert_no_sorry corners
assert_no_sorry mark
end LoopReceiver
