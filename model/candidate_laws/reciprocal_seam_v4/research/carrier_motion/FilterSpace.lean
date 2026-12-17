import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar parts of the common-filter and free-arrival comparison.
The registered contact rows, settings and count bounds are checked
separately. Positions and velocities are readings of preparations. -/

namespace ReciprocalSeamV4.FilterSpace

theorem squares (x y u r s v : ℝ) :
    (x^2+y^2+u^2)*(r^2+s^2+v^2) - (x*r+y*s+u*v)^2 =
    (x*s-y*r)^2 + (x*v-u*r)^2 + (y*v-u*s)^2 := by ring

/-- In any common basis the two diagonal readings give a lower
bound on the optimum. u and v are the determinant square roots. -/
theorem contrast (a b c d x y r s u v p q : ℝ)
    (h1 : a*b=x^2+y^2+u^2) (h2 : c*d=r^2+s^2+v^2)
    (hp : p^2=a*d) (hq : q^2=b*c) (hn : 0 ≤ p*q) :
    (p-q)^2 ≤ a*d+b*c - 2*(x*r+y*s+u*v) := by
  have hh : (p*q)^2-(x*r+y*s+u*v)^2 =
      (x*s-y*r)^2 + (x*v-u*r)^2 + (y*v-u*s)^2 := by
    rw [mul_pow,hp,hq,show a*d*(b*c)=a*b*(c*d) by ring,h1,h2]
    exact squares x y u r s v
  have le : x*r+y*s+u*v ≤ p*q := by
    by_contra! ht
    have h := mul_pos (sub_pos.mpr ht) (show 0 < x*r+y*s+u*v+p*q by linarith)
    nlinarith [sq_nonneg (x*s-y*r),sq_nonneg (x*v-u*r),sq_nonneg (y*v-u*s)]
  nlinarith

/-- The equality case when the off-diagonal entries agree after
division by the square roots of the determinants. -/
theorem sharp (x y u v : ℝ) :
    (x^2+y^2+1)*u*v = (x*u)*(x*v) + (y*u)*(y*v) + u*v := by ring

/-- Polarization of the determinant in the common reference chart. -/
theorem point (x y h r s k g f : ℝ) :
    (g*(x^2+y^2+h^2))*f + (f*(r^2+s^2+k^2))*g -
      2*((g*x)*(f*r)+(g*y)*(f*s)+(g*h)*(f*k)) =
    g*f*((x-r)^2+(y-s)^2+(h-k)^2) := by ring

/-- A single normalized response with planar readings x,y determines
the launch via v, u and the complementary weight d. -/
theorem first (x y h w u v : ℝ)
    (hx : 3*(1-w)*x = -v) (hy : 3*(1-w)*y = u)
    (hr : (1-w)*(x^2+y^2+h^2)=2*w) :
    1-w=2/(2+x^2+y^2+h^2) ∧
    u=3*(1-w)*y ∧ v= -3*(1-w)*x := by
  have ht : 0 < 2+x^2+y^2+h^2 := by nlinarith [sq_nonneg x,sq_nonneg y,sq_nonneg h]
  refine ⟨?_,hy.symm,?_⟩
  · apply (eq_div_iff (ne_of_gt ht)).2
    nlinarith
  · linarith

theorem fifth (w W : ℝ) (hw : (1-w)*W=2*w) (h : 0 ≤ W) :
    (1-w)/2 = 1/(2+W) := by
  apply (eq_div_iff (show 2+W ≠ 0 by linarith)).2
  nlinarith

/-- Three ordinary arrival frequencies recover all launch contrasts. -/
theorem arrival (a b c w u v : ℝ) (ha : 4*a=1+v)
    (hb : 2*b=1-w) (hc : 64*c=5-4*u+3*v) :
    w=1-2*b ∧ v=4*a-1 ∧ u=(5+3*(4*a-1)-64*c)/4 := by
  constructor
  · linarith
  constructor <;> linarith

/-- At the second stop the trace is known from the first location.
Only ratios of polarities enter the second reading. -/
theorem recoverScale (A B W S : ℝ) (ht : A+B=S)
    (hw : W*B=2*A) (h : 0 ≤ W) :
    B=2*S/(2+W) := by
  apply (eq_div_iff (show 2+W ≠ 0 by linarith)).2
  nlinarith

theorem second (a c w u v q r s A X Y : ℝ)
    (ha : A = a*w+q/8)
    (hx : X = c*u-s/8)
    (hy : Y = c*v+r/8) :
    q = 8*(A-a*w) ∧ r = 8*(Y-c*v) ∧ s = -8*(X-c*u) := by
  constructor
  · linarith
  constructor <;> linarith

/-- After removing the calibrated offsets the six readings at E
have two triangular blocks. Here a,b,c are the three late readings
after subtracting the known early contribution. -/
theorem early (a b c w u v : ℝ) (ha : a=v/8) (hb : b= -w/4)
    (hc : c=w/16-u/32-v/64) :
    w= -4*b ∧ u= -4*a-8*b-32*c ∧ v=8*a := by
  constructor
  · linarith
  constructor <;> linarith

theorem late (a b c q r s : ℝ) (ha : a= -s/32)
    (hb : b=q/8-r/16-7*s/64)
    (hc : c=7*q/64-17*r/128+13*s/256) :
    s= -32*a ∧ q= -58*a+68*b/5-32*c/5 ∧ r= -60*a+56*b/5-64*c/5 := by
  constructor
  · linarith
  constructor <;> linarith

theorem velocity (x y t : ℝ) (h : 0 < t) : x+t*((y-x)/t)=y := by
  field_simp
  ring

assert_no_sorry squares
assert_no_sorry contrast
assert_no_sorry sharp
assert_no_sorry point
assert_no_sorry first
assert_no_sorry fifth
assert_no_sorry arrival
assert_no_sorry recoverScale
assert_no_sorry second
assert_no_sorry early
assert_no_sorry late
assert_no_sorry velocity

end ReciprocalSeamV4.FilterSpace
