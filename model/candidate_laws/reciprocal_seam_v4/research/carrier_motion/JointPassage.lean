import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.JointPassage

/-- A return undoes the turn at the occupied port on every field history.
The coefficient may be complex and depends on the entire history. -/
theorem cancel {V : Type*} (turn undo : V → V)
    (h : Function.LeftInverse undo turn) (v : V) : undo (turn v) = v := h v

/-- Multiplication of the signed readout by the terminal weight
commutes with adding orthogonal final meter bins. -/
theorem marginal (a b c d f : ℝ) :
    (a*(1+f)/2-a*(1-f)/2)+(b*(1+f)/2-b*(1-f)/2)+
      (c*(1+f)/2-c*(1-f)/2)+(d*(1+f)/2-d*(1-f)/2)
        = (a+b+c+d)*f := by ring

/-- Pair signs select a dot product. -/
noncomputable def pair (g s t : ℝ) := (g^2-2*s*t*g)/3

theorem inner (g : ℝ) :
    -3/8*(pair g 1 1 - pair g 1 (-1) - pair g (-1) 1 + pair g (-1) (-1)) = g := by
  unfold pair
  ring

/-- Terms missing any of the three reversed settings cancel. -/
noncomputable def response (a b c d e f g v x y z : ℝ) :=
    (a+b*x+c*y+d*z+e*x*y+f*x*z+g*y*z+v*x*y*z)/3

theorem orientation (a b c d e f g v : ℝ) :
    let F := response a b c d e f g v
    3/8*(F 1 1 1 - F 1 1 (-1) - F 1 (-1) 1 + F 1 (-1) (-1) -
      F (-1) 1 1 + F (-1) 1 (-1) + F (-1) (-1) 1 - F (-1) (-1) (-1)) = v := by
  simp only [response]
  ring

/-- Trace of [c]×[b]×[a]× after the first two have been multiplied. -/
theorem signedTrace (a b c d e f g h i : ℝ) :
    d*h*c-d*i*b-e*g*c+e*i*a+f*g*b-f*h*a =
      a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g) := by ring

/-- Scalar triple product squared equals the Gram determinant. -/
theorem volume (a b c d e f g h i : ℝ) :
    let p := a^2+b^2+c^2
    let q := d^2+e^2+f^2
    let r := g^2+h^2+i^2
    let u := a*d+b*e+c*f
    let v := a*g+b*h+c*i
    let w := d*g+e*h+f*i
    p*q*r+2*u*v*w-p*w^2-q*v^2-r*u^2 =
       (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))^2 := by
  dsimp
  ring

/-- With the first axis fixed, the base fixes both in-plane coordinates.
The signed signal gives the last height and fixes the top edge length. -/
theorem height (u v w vol y : ℝ) (hy : y ≠ 0) (h : y^2=1-u^2)
    (hv : vol^2 = 1+2*u*v*w-u^2-v^2-w^2) :
    u*v + y*((w-u*v)/y) = w ∧
      v^2 + ((w-u*v)/y)^2 + (vol/y)^2 = 1 ∧ y*(vol/y)=vol := by
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    ring
  · rw [div_pow, div_pow, add_assoc, ← add_div]
    field_simp
    rw [hv,h]
    ring
  · field_simp

/-- Convert a velocity component by the locally measured ratio of
write lengths. Reflection reverses the last component. -/
theorem change (x a b : ℝ) (ha : 0<a) (hb : 0<b) :
    x/a = (b/a)*(x/b) ∧ x/a = -(b/a)*(-x/b) := by
  constructor <;> field_simp

/-- The common line and the last two mixed signed comparisons put
the new direction into the first frame. -/
theorem delivery (s u h r j x y z : ℝ) (hs : s ≠ 0)
    (hx : -x=h) (hy : u*x+s*y=r) (hz : s*z=j) :
    x = -h ∧ y=(r+u*h)/s ∧ z=j/s := by
  refine ⟨by linarith, ?_, ?_⟩
  · rw [eq_div_iff hs]
    linear_combination hy + u * hx
  · rw [eq_div_iff hs]
    linear_combination hz

/-- Reversal of just the relative side leaves the distance to
the third point unchanged and changes the square from the fourth. -/
theorem side (s a b v j : ℝ) (hs : s ≠ 0) :
    a+(-j/s)^2=a+(j/s)^2 ∧
      (b + (v/s+j/s)^2) - (b + (v/s-j/s)^2)=4*v*j/s^2 := by
  constructor
  · ring
  · field_simp
    ring

assert_no_sorry delivery
assert_no_sorry side
assert_no_sorry cancel
assert_no_sorry marginal
assert_no_sorry inner
assert_no_sorry orientation
assert_no_sorry signedTrace
assert_no_sorry volume
assert_no_sorry height
assert_no_sorry change
end ReciprocalSeamV4.JointPassage
