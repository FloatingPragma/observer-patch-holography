import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! The radial hop has two lengths. Matching a single relativistic kinetic
energy through sixth order is impossible when the fourth moment is nonzero.
These are coefficient identities, not a momentum calibration. -/
namespace OPH.ReciprocalSeam.RecoilShell

/-- Translation by δ and 2δ gives moments of orders 2,4,6. -/
theorem aperture (a b δ : ℝ) :
    25 * ((a+16*b)*δ^4)^2 - 16 * ((a+4*b)*δ^2) * ((a+64*b)*δ^6)
      = 9 * ((a-16*b)*δ^4)^2 := by ring

/-- Equate the terms at orders four and six in p² = α K² + β K
where K = B p²/2 - C p⁴/24 + D p⁶/720 + O(p⁸). -/
theorem shell {α β B C D : ℝ} (hβ : β ≠ 0)
    (h4 : 6*α*B^2 = β*C) (h6 : 30*α*B*C = β*D) :
    B*D = 5*C^2 := by
  apply mul_left_cancel₀ hβ
  linear_combination 5*C*h4 - B*h6

theorem incompatible (a b δ α β : ℝ) (hβ : β ≠ 0)
    (hC : (a+16*b)*δ^4 ≠ 0)
    (h4 : 6*α*((a+4*b)*δ^2)^2 = β*((a+16*b)*δ^4))
    (h6 : 30*α*((a+4*b)*δ^2)*((a+16*b)*δ^4) = β*((a+64*b)*δ^6)) :
    False := by
  have he := aperture a b δ
  rw [show ∀ x y : ℝ, 16*x*y = 16*(x*y) from fun x y => mul_assoc _ _ _,
      shell hβ h4 h6] at he
  nlinarith only [he, sq_pos_of_ne_zero hC, sq_nonneg ((a-16*b)*δ^4)]

/-- For a finite comparison, the third gain has to lie on the same
straight line as the first two in the (K,j²/K) plot. -/
theorem held {x y z A B : ℝ} (hx : x ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0)
    (h1 : 1 = A*x^2 + B*x) (h2 : 4 = A*y^2 + B*y)
    (h3 : 9 = A*z^2 + B*z) :
    (4/y - 1/x)*(z-x) = (9/z - 1/x)*(y-x) := by
  have line (k t : ℝ) (h : k = A*t^2 + B*t) (ht : t ≠ 0) : k/t = A*t+B := by
    rw [h]
    field_simp
  rw [line _ _ h1 hx, line _ _ h2 hy, line _ _ h3 hz]
  ring

assert_no_sorry aperture
assert_no_sorry shell
assert_no_sorry incompatible
assert_no_sorry held
end OPH.ReciprocalSeam.RecoilShell
