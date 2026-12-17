import Mathlib.Data.Real.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed turn comparisons on one connected component. The two-pulse
calibration and measured incidence are premises. These comparisons are
scalar reports from a returned colour, with no optical speed assumed. -/

namespace ReciprocalSeamV4.TurnSurvey

open Matrix

/-- Average over the two launch signs after the independent detector
sign has given half the signed return. The isotropic trace has weight 1/3.
The entries of the two antisymmetric parts are x,y,z and a,b,c. -/
theorem contrast (u v w x y z a b c s : ℝ) :
    let r := s^2 * (-z*c - y*b - z*c - x*a - y*b - x*a)
    let pp := u + v + w + r
    let pm := u + v - w - r
    let mp := u - v + w - r
    let mm := u - v - w + r
    (pm + mp - pp - mm) / 24 = s^2 / 3 * (x*a + y*b + z*c) := by
  dsimp
  ring

/-- The four choices of ends measure the product of the two
half differences, component by component. -/
theorem tips (a b c d : ℝ) :
    (a*c - a*d - b*c + b*d)/4 = ((a-b)/2)*((c-d)/2) := by ring

variable {Site Edge : Type*} [Fintype Site] [Fintype Edge]

/-- A signed path average h that is a gradient and carries one unit
to j from i returns the equal-weight relay displacement. -/
theorem path [DecidableEq Site] (B : Matrix Edge Site ℝ)
    (d h : Edge → ℝ) (x v : Site → ℝ) (i j : Site)
    (flow : Bᵀ *ᵥ h = Pi.single j 1 - Pi.single i 1)
    (grad : h = B *ᵥ v)
    (relay : Bᵀ *ᵥ d = Bᵀ *ᵥ (B *ᵥ x)) :
    h ⬝ᵥ d = x j - x i := by
  have aux : h ⬝ᵥ d = h ⬝ᵥ (B *ᵥ x) := by
    rw [grad, dotProduct_comm (B *ᵥ v) d, dotProduct_mulVec, ← mulVec_transpose, relay]
    rw [mulVec_transpose, ← dotProduct_mulVec, dotProduct_comm]
  rw [aux, dotProduct_mulVec, ← mulVec_transpose, flow, sub_dotProduct]
  simp

omit [Fintype Site] in
/-- Two independent edge draws give the squared displacement on one
axis. Sum over axes to obtain the squared range. -/
theorem independent (d h : Edge → ℝ) :
    (∑ e, ∑ f, h e * h f * (d e * d f)) = (h ⬝ᵥ d)^2 := by
  rw [sq, dotProduct, Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- A direct link has selection probability p. Its displacement a can
differ from the mean m. Compare to the conditional mean b off that link.
The omitted conditional variance can only increase the excess. -/
theorem shared_tree (p a b m : ℝ) (mean : m = p*a + (1-p)*b) :
    (1-p)*(p*a^2+(1-p)*b^2-m^2) = p*(a-m)^2 := by
  rw [mean]
  ring

assert_no_sorry contrast
assert_no_sorry tips
assert_no_sorry path
assert_no_sorry independent
assert_no_sorry shared_tree

end ReciprocalSeamV4.TurnSurvey
