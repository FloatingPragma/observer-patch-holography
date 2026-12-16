import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Seven placements in an orthogonal blank and one extra corner.
The geodesic expansion and a common physical calibration are hypotheses.
We compute only the linear coefficient, without any remainder estimate. -/

namespace ReciprocalSeam.ScreenSign
noncomputable section

/-- Coefficients on the three orthogonal axes, with origin O. -/
abbrev V := ℝ × ℝ × ℝ
def O : V := (0,0,0)
def X : V := (1,0,0)
def Y : V := (0,1,0)
def Z : V := (0,0,1)
def P : V := (1,1,0)
def Q : V := (1,0,1)
def R : V := (0,1,1)
def H : V := (0,-1,-1)

/-- Affine dependence on O,X,Y,Z,P,Q,R, respectively. -/
structure Closure (o x y z p q r : ℝ) : Prop where
  total : o+x+y+z+p+q+r = 0
  alongX : x+p+q = 0
  alongY : y+p+r = 0
  alongZ : z+q+r = 0

/-- Minus the sum over unordered pairs of the two coefficients times
their squared range. The same linear form applies to slopes. -/
def seven (D : V → V → ℝ) (o x y z p q r : ℝ) :=
  -(o*(x*D O X + y*D O Y + z*D O Z + p*D O P + q*D O Q + r*D O R)
   +x*(y*D X Y + z*D X Z + p*D X P + q*D X Q + r*D X R)
   +y*(z*D Y Z + p*D Y P + q*D Y Q + r*D Y R)
   +z*(p*D Z P + q*D Z Q + r*D Z R)
   +p*(q*D P Q + r*D P R) + q*r*D Q R)

def eighth (D : V → V → ℝ) :=
  3*(D O Y + D O Z + D O H) - D Y Z - D Y H - D Z H

/-- The isotropic contribution to the squared geodesic chord slope.
a,b,c are the squared blank lengths of X,Y,Z. -/
def chord (k a b c : ℝ) (u v : V) :=
  -k/3 * (a*b*(u.1*v.2.1-u.2.1*v.1)^2 + a*c*(u.1*v.2.2-u.2.2*v.1)^2
    + b*c*(u.2.1*v.2.2-u.2.2*v.2.1)^2)

variable {o x y z p q r : ℝ}

theorem trace_zero (h : Closure o x y z p q r) (a b c : ℝ) :
    x*a+y*b+z*c+p*(a+b)+q*(a+c)+r*(b+c) = 0 := by
  calc
    _ = a*(x+p+q)+b*(y+p+r)+c*(z+q+r) := by ring
    _ = 0 := by rw [h.alongX, h.alongY, h.alongZ]; ring

/-- A single ambient coordinate. Sum this identity over any Cartesian frame. -/
theorem seven_square (h : Closure o x y z p q r) (f : V → ℝ) :
    seven (fun u v => (f u-f v)^2) o x y z p q r =
      (o*f O+x*f X+y*f Y+z*f Z+p*f P+q*f Q+r*f R)^2 := by
  have ho : o = -(x+y+z+p+q+r) := by linarith [h.total]
  rw [ho]
  unfold seven
  ring

theorem eighth_square (f : V → ℝ) :
    eighth (fun u v => (f u-f v)^2) = (f Y+f Z+f H-3*f O)^2 := by
  unfold eighth
  ring

/-- Arbitrary station velocities about the calibrated blank make only
quadratic contributions to both Euclidean closures, per coordinate. -/
theorem drift (h : Closure o x y z p q r) (a b c t : ℝ) (v : V → ℝ) :
    let f := fun u : V => a*u.1+b*u.2.1+c*u.2.2+t*v u
    seven (fun i j => (f i-f j)^2) o x y z p q r =
      t^2 * seven (fun i j => (v i-v j)^2) o x y z p q r ∧
    eighth (fun i j => (f i-f j)^2) = t^2 * eighth (fun i j => (v i-v j)^2) := by
  dsimp only
  rw [seven_square h, seven_square h, eighth_square, eighth_square]
  have hx : x = -p-q := by linarith [h.alongX]
  have hy : y = -p-r := by linarith [h.alongY]
  have hz : z = -q-r := by linarith [h.alongZ]
  rw [hx,hy,hz, ← mul_pow, ← mul_pow]
  dsimp [O, X, Y, Z, P, Q, R, H]
  constructor <;> apply congrArg (fun z : ℝ => z^2) <;> ring

theorem seven_value (h : Closure o x y z p q r) (k a b c : ℝ) :
    seven (chord k a b c) o x y z p q r =
      -(k*(a*b*p^2+a*c*q^2+b*c*r^2)/3) := by
  have hx : x = -p-q := by linarith [h.alongX]
  have hy : y = -p-r := by linarith [h.alongY]
  have hz : z = -q-r := by linarith [h.alongZ]
  rw [hx,hy,hz]
  dsimp [seven, chord, O, X, Y, Z, P, Q, R]
  ring

theorem seven_strict (h : Closure o x y z p q r)
    (hn : ¬ (o=0 ∧ x=0 ∧ y=0 ∧ z=0 ∧ p=0 ∧ q=0 ∧ r=0))
    {k a b c : ℝ} (hk : 0<k) (ha : 0<a) (hb : 0<b) (hc : 0<c) :
    seven (chord k a b c) o x y z p q r < 0 := by
  rw [seven_value h]
  apply neg_lt_zero.mpr
  apply div_pos (mul_pos hk _) (by linarith)
  have np := mul_nonneg (mul_pos ha hb).le (sq_nonneg p)
  have nq := mul_nonneg (mul_pos ha hc).le (sq_nonneg q)
  have nr := mul_nonneg (mul_pos hb hc).le (sq_nonneg r)
  by_cases ep : p = 0
  · by_cases eq : q = 0
    · have er : r ≠ 0 := by
        intro er
        apply hn
        rcases h with ⟨ht,hx,hy,hz⟩
        repeat' first | apply And.intro | linarith
      linarith [mul_pos (mul_pos hb hc) (sq_pos_of_ne_zero er)]
    · linarith [mul_pos (mul_pos ha hc) (sq_pos_of_ne_zero eq)]
  · linarith [mul_pos (mul_pos ha hb) (sq_pos_of_ne_zero ep)]

theorem eighth_value (k a b c : ℝ) : eighth (chord k a b c) = k*b*c := by
  dsimp [eighth, chord, O, Y, Z, H]
  ring

theorem eighth_strict {k a b c : ℝ} (hk : 0<k) (hb : 0<b) (hc : 0<c) :
    0 < eighth (chord k a b c) := by
  rw [eighth_value]
  exact mul_pos (mul_pos hk hb) hc

assert_no_sorry trace_zero
assert_no_sorry seven_square
assert_no_sorry eighth_square
assert_no_sorry drift
assert_no_sorry seven_value
assert_no_sorry seven_strict
assert_no_sorry eighth_value
assert_no_sorry eighth_strict

end
end ReciprocalSeam.ScreenSign
