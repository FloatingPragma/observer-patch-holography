import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! The phase slopes, selector law, local velocity formula and field
asymptotics in NOTE.md are hypotheses. The positions are read physically
at the two adjacent compensators, not at the active apertures. -/
namespace ReciprocalSeam.Dispersion
set_option autoImplicit false

/-- The scalar inferred from a two-hand interference test contains both
time orders. Reflection gives the reverse order as d(1-j,1-i). -/
theorem impulse (h d00 d01 d10 d11 gamma01 gamma10 vA vB : ℝ)
    (off1 : gamma01 = 2*d01) (off2 : gamma10 = 2*d10)
    (left : vA = h/2 * ((d10 + d00) - (d11 + d01)))
    (right : vB = h/2 * ((d01 + d11) - (d00 + d10))) :
    vA + vB = 0 ∧
    vB - h/4*(gamma01-gamma10) = h/2*(d11-d00) := by
  constructor
  · linear_combination left + right
  · linear_combination right - (h/4)*off1 + (h/4)*off2

/-- The local velocity also follows from two clock ratios and the
measured baseline phases. The rate units have been matched. -/
theorem hands (h near far rn rf d0 d1 v : ℝ)
    (n : d0 = near*rn) (f : d1 = far*rf)
    (read : v = h/2*(d1-d0)) :
    v = h/2*(far*rf-near*rn) := by rw [read,n,f]

/-- The native initial velocity is proportional to position coherence.
Swapping which bond each arm controls reverses this part at equal recoil. -/
theorem mapping (h c x y v w common : ℝ)
    (first : v = common + c*h/2*(y-x))
    (second : w = common + c*h/2*(x-y)) :
    (v+w)/2 = common ∧ v-w = c*h*(y-x) := by
  constructor
  · linear_combination first/2 + second/2
  · linear_combination first - second

/-- Finite difference in the constant overlap limit. -/
theorem flat_overlap (r w a b h v : ℝ)
    (near : (r-1)*a=w) (far : (r+1)*b=w)
    (read : 4*v=h*(b-a)) :
    2*(r^2-1)*v = -h*w := by
  linear_combination ((r^2-1)/2)*read + (h*(r-1)/2)*far - (h*(r+1)/2)*near

/-- A reciprocal velocity comparison detects the sign despite bounded
phase and clock errors. d is the bound on the diagonal difference. -/
theorem sign (h d v x y a b err : ℝ)
    (hp : 0 < h) (reaction : v = h/4*(x-y) + h/2*a)
    (diagonal : a ≤ d) (propagation : x-y ≤ b + err)
    (inward : b + err + 2*d < 0) :
    v < 0 := by
  have hx : x-y + 2*a < 0 := by linarith
  have hv := mul_neg_of_pos_of_neg hp hx
  linarith

assert_no_sorry impulse
assert_no_sorry hands
assert_no_sorry mapping
assert_no_sorry flat_overlap
assert_no_sorry sign
end ReciprocalSeam.Dispersion
