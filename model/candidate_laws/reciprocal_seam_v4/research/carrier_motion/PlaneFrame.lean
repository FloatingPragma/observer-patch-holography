import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PlaneFrame

noncomputable def invPulse (t x y z : ℂ) := -t^2+x^2+y^2+z^2

/-- A time shift and two planar shifts determine three coordinates
of the complex separation. Width and location can both be unknown. -/
theorem differences (t x y z h a b c : ℂ) :
    invPulse (t-h) x y z - invPulse t x y z + h^2 = 2*h*t ∧
    invPulse t x y z - invPulse t (x-a) y z + a^2 = 2*a*x ∧
    invPulse t x y z - invPulse t (x-b) (y-c) z + b^2+c^2 =
      2*(b*x+c*y) := by
  unfold invPulse
  constructor
  · ring
  constructor <;> ring

/-- The oblique planar baseline does not require a right angle. -/
theorem solve (a b c x y : ℂ) (ha : a ≠ 0) (hc : c ≠ 0) :
    (b*x+c*y-(a*x)*b/a)/c=y := by
  field_simp
  ring

/-- A single source derivative gives the remaining separation. -/
theorem odd (s z : ℂ) (hs : s ≠ 0) : (2*z/s^2)*s^2/2=z := by
  field_simp

/-- After the other components are known the last detector component
is fixed provided this tag resolves the source normal. -/
theorem normal (a z n : ℂ) (hz : z ≠ 0) : (a-(a-z*n))/z=n := by
  field_simp
  ring

/-- Independent frequency slopes cancel an unknown range and epoch. -/
theorem slope (x u w h : ℝ) (hh : h ≠ 0) :
    ((x+2*(u+w)*h)-x)/(2*h)-w=u := by
  field_simp
  ring

theorem beams (u v r : ℝ) (hu : 0 < u) (hr : 0 < r) :
    ((u+r*v)-(u-r*v))/(r*((u+r*v)+(u-r*v)))=v/u := by
  have den : (u+r*v)+(u-r*v)=2*u := by ring
  rw [den]
  field_simp
  ring

/-- One component of a measured width in the other instrument.
Local rest smoothing must be removed before transforming. -/
theorem smooth (transmitted sender receiver σ : ℝ) :
    transmitted+σ*sender=transmitted+σ*receiver ↔
      σ=0 ∨ sender=receiver := by
  rw [add_right_inj, ← sub_eq_zero, ← mul_sub, mul_eq_zero, sub_eq_zero]

/-- Under any affine comparison the proper time of the new mark,
rather than the original clock reading, selects the event. -/
theorem matched (x t v u mark : ℝ) (hu : u ≠ 0) :
    let r := (mark-t)/u
    t+r*u=mark ∧ x+r*v=x+(mark-t)*(v/u) := by
  dsimp
  constructor <;> field_simp
  ring

assert_no_sorry differences
assert_no_sorry solve
assert_no_sorry odd
assert_no_sorry normal
assert_no_sorry slope
assert_no_sorry beams
assert_no_sorry smooth
assert_no_sorry matched

end ReciprocalSeamV4.PlaneFrame
