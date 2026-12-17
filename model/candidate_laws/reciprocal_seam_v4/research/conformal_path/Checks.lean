import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities used in the path, sky and one-lag comparisons.
These identities do not formalize the continuum limits. -/
namespace ReciprocalSeamV4.Conformal
open Complex

/-- The unnormalised exchange wave obeys the two contact identities
after clearing h, k. The second cancels the residual for a doubly
occupied bond with the scattered amplitude. -/
theorem contact (h k : ℂ) :
    let a := (1 - I) / 2
    let b := (1 + I) / 2
    let residual := fun x y : ℂ =>
      x * (y - 1 - I) - (a*x + b*(x - 1 - I)) * (b*y + a*(y - 1 - I))
    b*h + a*(h-1-I) = h-1 ∧
    a*h + b*(h-1-I) = h-I ∧
    residual h k = -I*(h-k+1) ∧
    (h-k-1)*residual h k + (1+h-k)*residual k h = 0 := by
  dsimp
  have h2 : I ^ 2 = -1 := I_sq
  have h3 : I ^ 3 = -I := by rw [pow_succ, h2, neg_one_mul]
  have h4 : I ^ 4 = 1 := by rw [show 4 = 2*2 by rfl, pow_mul, h2]; ring
  repeat' constructor
  all_goals ring_nf
  all_goals simp only [h2, h3, h4]
  all_goals ring

/-- The norm difference squared between the two orders is the
mixed-permutation weight times 3/4. Apply to real and imaginary parts. -/
theorem two_orders (x y z : ℝ) :
    ((y-z)^2 + (z-x)^2 + (x-y)^2)/4 =
    (3/4)*(x^2 + y^2 + z^2 - (x+y+z)^2/3) := by ring

/-- Three signed differences suffice to eliminate the unknown origin
from a tetrahedral delay comparison. The spatial variables include 1/√3. -/
theorem delays (t x y z : ℝ) :
    let a := x+y+z-t
    let b := x-y-z-t
    let c := -x+y-z-t
    let d := -x-y+z-t;
    -(a+b+c+d)/4 = t ∧ (a+b-c-d)/4 = x ∧
    (a-b+c-d)/4 = y ∧ (a-b-c+d)/4 = z := by
  dsimp
  repeat' constructor
  all_goals ring

/-- On a free Maxwell channel any proposed one-lag ceiling q < 1
fails. Here u is the fractional loss h/(2r+h) at a fixed physical lag. -/
theorem maxwell {q u : ℝ} (small : 4*u < 1-q) :
    q < (1-u)^4 := by
  have cert : 0 ≤ u^2 * ((u-2)^2 + 2) :=
    mul_nonneg (sq_nonneg _) (by linarith [sq_nonneg (u-2)])
  linarith

assert_no_sorry contact
assert_no_sorry two_orders
assert_no_sorry delays
assert_no_sorry maxwell
end ReciprocalSeamV4.Conformal
