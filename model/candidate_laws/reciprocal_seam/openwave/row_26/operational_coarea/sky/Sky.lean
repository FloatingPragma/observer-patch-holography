import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite angular concentration and the trace required for a rest-ball projection.
The common clock, angular support, physical units and small-cut expansions
are hypotheses of the interpretation, independent of this algebra. -/

namespace ReciprocalSeam.Sky
noncomputable section
set_option autoImplicit false

/-- In coordinates rotated to put the chosen direction at (t,t,t),
four regular tetrahedron directions integrate the quadratic exactly. -/
theorem tetrahedron (t : ℝ) (ht : 3*t^2 = 1)
    (c x y z xx yy zz xy yz zx : ℝ) :
    let q := fun a b d : ℝ =>
      c+x*a+y*b+z*d+xx*a^2+yy*b^2+zz*d^2+xy*a*b+yz*b*d+zx*d*a
    q t t t + q t (-t) (-t) + q (-t) t (-t) + q (-t) (-t) t =
      4*(c+(xx+yy+zz)/3) := by
  dsimp
  linear_combination 4*(xx+yy+zz)/3 * ht

/-- The polynomial has normalized mean one. Each actual density is nonnegative
and agrees with that polynomial up to ε on the four directions. -/
theorem concentration (a b c d x y z w ε : ℝ)
    (mean : a+b+c+d = 4) (hx : x-a ≤ ε) (hy : y-b ≤ ε)
    (hz : z-c ≤ ε) (hw : w-d ≤ ε)
    (py : 0 ≤ y) (pz : 0 ≤ z) (pw : 0 ≤ w) :
    x ≤ 4+4*ε := by linarith

/-- Even giving one face the entire angle of every incident triangle,
a peak-density cap limits its share. Allow share and angle errors separately. -/
theorem support (A Ω measuredA measuredΩ dA dΩ k : ℝ)
    (bound : A ≤ k*Ω) (pos : 0 ≤ k)
    (a : measuredA-A ≤ dA) (o : Ω-measuredΩ ≤ dΩ) :
    measuredA-dA ≤ k*(measuredΩ+dΩ) := by
  linarith [mul_le_mul_of_nonneg_left o pos]

/-- Divide the area coefficients by π ℓ⁴. t is Ric(u,u), s the spatial
trace. D is the null loss at fixed affine length and P the proper loss
at fixed proper volume. All refer to the same reference subtraction. -/
theorem projection (D P t s : ℝ)
    (null : D = (2/3)*(t+s/3)) (proper : P = (4/15)*(t+s)/2) :
    P = 3*D/5 - 4*t/15 := by linarith

/-- Adding h times the metric to Ricci leaves the null average unchanged. -/
theorem missing_trace (t s h : ℝ) :
    (t-h)+(s+3*h)/3 = t+s/3 ∧
    ((t-h)+(s+3*h))/2 = (t+s)/2+h := by constructor <;> ring

assert_no_sorry tetrahedron
assert_no_sorry concentration
assert_no_sorry support
assert_no_sorry projection
assert_no_sorry missing_trace

end
end ReciprocalSeam.Sky
