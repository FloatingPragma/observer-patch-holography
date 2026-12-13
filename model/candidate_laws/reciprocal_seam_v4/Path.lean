import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar checks for the two-link control in test_independent.py.
The hypothesis on a simultaneous update uses the equal-charge path modes
and their one-record phases. The matching update has at most one active
edge. This comparison concerns the terminal colour tag at the far end. -/
namespace ReciprocalSeamV4.Path

/-- With the common field price removed, the first column of the
adjugate of x I - H also gives the characteristic polynomial. -/
theorem resolvent (g d x : ℝ) :
    let a := (x - 2*g)*(x - g - d) - g^2
    let b := -g*(x - g - d)
    let c := g^2
    (x - g)*a + g*b =
      x^3 - (4*g + d)*x^2 + 3*g*(g + d)*x - d*g^2 ∧
    g*a + (x - 2*g)*b + g*c = 0 ∧
    g*b + (x - g - d)*c = 0 := by
  dsimp
  constructor
  · ring
  constructor <;> ring

/-- The endpoint weights are 1/3, -1/2, 1/6 at frequencies 0, π/4, 3π/4.
Writing r for √2, the following is the squared terminal amplitude. -/
theorem two_hops {r : ℝ} (root : r^2 = 2) :
    let re := 1/3 - r/4 - r/12
    let im := r/4 - r/12
    re^2 + im^2 = (7 - 4*r)/18 ∧ 373/5000 < re^2 + im^2 := by
  dsimp
  have upper : r < 14143/10000 := by
    nlinarith [sq_nonneg (r - 14143/10000)]
  constructor <;> nlinarith

/-- A single matching layer cannot pass a tag through both contacts.
The overlap control predicts a different probability. -/
theorem single_layer {p q r : ℝ} (root : r^2 = 2) (disjoint : p = 0 ∨ q = 0) :
    p*q = 0 ∧ p*q < (7 - 4*r)/18 := by
  have h := two_hops root
  have lower := h.2
  rw [h.1] at lower
  have zero := mul_eq_zero.mpr disjoint
  exact ⟨zero, by linarith only [lower, zero]⟩

assert_no_sorry resolvent
assert_no_sorry two_hops
assert_no_sorry single_layer
end ReciprocalSeamV4.Path
