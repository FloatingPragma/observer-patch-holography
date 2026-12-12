import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Transfer identities for the three phase rates derived in NOTE.md.
The three-moment calculation and the status of the clock are separate. -/
namespace ReciprocalSeam.FourStock.Standard

noncomputable def first (e g l r u f c : ℝ) :=
  3/2 + f/8 + (e*(l+r) - g*u)*c
noncomputable def middle (e g u f c : ℝ) :=
  -1/2 + f/8 + (g-e)*u*c
noncomputable def last (e g r u f c : ℝ) :=
  f/8 + (e*u - 2*g*r)*c
noncomputable def hand (e g l r u f c : ℝ) :=
  first e g l r u f c + 3*middle e g u f c - 4*last e g r u f c

theorem compensated (e g l r u f c : ℝ) :
    hand e g l r u f c = c * hand e g l r u 0 1 := by
  unfold hand first middle last
  ring

theorem dilation (e g l r u f c s w : ℝ) (circle : c^2 + s^2 = 1) :
    (w * hand e g l r u f c)^2 + (w*s * hand e g l r u 0 1)^2 =
      (w * hand e g l r u 0 1)^2 := by
  rw [compensated]
  linear_combination w^2 * (hand e g l r u 0 1)^2 * circle

theorem balanced (e g l r f : ℝ) :
    4*(1/2 + middle e g (2*r) f 1 + last e g r (2*r) f 1) = f ∧
    hand e g l r (2*r) f 1 = 12*(g-e)*r + e*(l-r) := by
  unfold hand first middle last
  constructor <;> ring

theorem sensitive (e g l r f : ℝ) :
    4*(first e g l r (l+r) f 1 + middle e g (l+r) f 1 - 1) = f ∧
    hand e g l r (l+r) f 1 = 12*(g-e)*r + (2*g-6*e)*(l-r) ∧
    first e g l r (l+r) f 1 - last e g r (l+r) f 1 - 3/2 = -g*(l-r) := by
  unfold hand first middle last
  refine ⟨?_,?_,?_⟩ <;> ring

theorem release (e g l r f chi mu : ℝ) :
    -chi*f*g - (5/2)*mu*(first e g l r (l+r) f 1 - last e g r (l+r) f 1 - 3/2)
      = g*(-chi*f + (5/2)*mu*(l-r)) := by
  rw [(sensitive e g l r f).2.2]
  ring

theorem difference (e g l r f mu : ℝ) :
    (5/2)*mu*(hand e g l r (2*r) f 1 - hand e g l r (l+r) f 1)
      = (7*e-2*g)*((5/2)*mu*(l-r)) := by
  rw [(balanced e g l r f).2, (sensitive e g l r f).2.1]
  ring

theorem primitive (x y z : ℝ) (translation : x+y+z = 0)
    (price : 3*x/2-y/2 = 0) : y = 3*x ∧ z = -4*x := by
  constructor
  · linear_combination -2 * price
  · linear_combination translation + 2 * price

assert_no_sorry difference
assert_no_sorry primitive
assert_no_sorry compensated
assert_no_sorry dilation
assert_no_sorry balanced
assert_no_sorry sensitive
assert_no_sorry release
end ReciprocalSeam.FourStock.Standard
