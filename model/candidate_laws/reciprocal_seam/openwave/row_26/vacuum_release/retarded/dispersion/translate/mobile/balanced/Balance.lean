import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Axial release on the two paths of NOTE.md.
The full exchange reduction, translation, commuting writes and measured
visibilities are independent hypotheses of this finite calculation. -/
namespace ReciprocalSeam.FourStock

/-- Double commutator on the eight advances, with an additional
price gradient f per pitch. The first and third advance use the same face. -/
noncomputable def read (h f t b c d e g i : ℝ) :=
  -h * ((1/2 + f/8)*t + (2 + f/8)*b + (-1/2 + f/8)*t +
        (-2 + f/8)*c + (3/2 + f/8)*d + (-1/2 + f/8)*e +
        (f/8)*g + (-1 + f/8)*i)

noncomputable def recoil (h t l r : ℝ) := h/8 * (2*t + 2*l + 4*r)

theorem cancel (h f t l r : ℝ) :
    read h f t l l r r r r = -f * recoil h t l r := by
  unfold read recoil
  ring

theorem active (h f t l r : ℝ) :
    read h f t r l r l r r = -f * recoil h t l r + (5/2)*h*(l-r) := by
  unfold read recoil
  ring

theorem distinguish (h f t l r : ℝ) (s : recoil h t l r ≠ 0) :
    read h f t l l r r r r = 0 ↔ f = 0 := by
  rw [cancel, mul_eq_zero, neg_eq_zero, or_iff_left s]

theorem work (x y z k : ℝ)
    (balance : 16*(x-y)*k^2 = 16*z) :
    (-16*x+16*y)*k^2 + (8*z+8*z) = 0 := by
  linear_combination -balance

assert_no_sorry cancel
assert_no_sorry active
assert_no_sorry distinguish
assert_no_sorry work
end ReciprocalSeam.FourStock
