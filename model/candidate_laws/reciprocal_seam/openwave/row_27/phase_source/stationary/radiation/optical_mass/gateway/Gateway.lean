import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Real identities for the gateway experiment. S,C stand for sin h, cos h.
The charged loop, the pulse implementation and the free band are separate
hypotheses, tested on the same copies in the accompanying calculation. -/
namespace ReciprocalSeam.Gateway
set_option autoImplicit false

-- Sum both order exits before comparing the colours.
theorem overlap (c s x y : ℝ) (unit : x^2+y^2=1) :
    ((s-c*y)*(c-s*y)+c*x*(s*x) + (s+c*y)*(c+s*y)+c*x*(s*x))/2 = 2*s*c ∧
    ((s-c*y)*(s*x)-c*x*(c-s*y) + (s+c*y)*(s*x)-c*x*(c+s*y))/2 =
      (s^2-c^2)*x := by
  constructor
  · linear_combination c*s*unit
  · ring

theorem contrast (blank occupied S C : ℝ) :
    (occupied*S - blank*S)*S/3 = -(blank-occupied)*S^2/3 ∧
    -(occupied*S - blank*S)*C/3 = (blank-occupied)*S*C/3 := by
  constructor <;> ring

theorem fromClock (d S C h w k : ℝ) (hh : h ≠ 0) (hs : S ≠ 0) (hk : k ≠ 0) :
    let loss := d*S*C/(3*h)
    let response := w^2*C*d/(2*k)
    response = 3*h*w^2*loss/(2*k*S) ∧
    loss*w^2*3 = (response/(2*h))*(4*k*S) := by
  dsimp
  constructor <;> field_simp
  ring

-- Imaginary part on a real bond after removing products of perturbations.
theorem bond (h a b dx dy sx sy : ℝ) :
    h*((a*(1+dx))*(b*h*sy) - (a*h*sx)*(b*(1+dy))
        - a*dx*(b*h*sy) + (a*h*sx)*(b*dy)) =
    h^2*a*b*(sy-sx) := by ring

theorem mobility (h : ℝ) (measured : h=1/3) :
    h*(3*h/2)=1/6 := by rw [measured]; norm_num

theorem delay (t loss : ℝ) (late : loss < t) (early : t < 3*loss) :
    0 < t-loss ∧ t-3*loss < 0 := by constructor <;> linarith

assert_no_sorry overlap
assert_no_sorry contrast
assert_no_sorry fromClock
assert_no_sorry bond
assert_no_sorry mobility
assert_no_sorry delay
end ReciprocalSeam.Gateway
