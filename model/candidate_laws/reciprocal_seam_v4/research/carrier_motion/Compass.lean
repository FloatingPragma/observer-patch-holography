import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.Compass

/-- The three off-diagonal classes of the one-write click matrix.
On odd vectors the two nontrivial classes have opposite signs. -/
theorem slow (a b c d m : ℝ) (s : 2 < m)
    (db : 70/100 < d) (ab : 54/1000 < a)
    (bb : b < 4/1000) (bp : 0 < b) (cb : c < 1/1000) :
    d+c-(a+b) < d-c+m*(a-b) ∧
    d-c-m*(a-b) < d-c+m*(a-b) ∧ 0 < d-c+m*(a-b) := by
  have t : 1/10 < m*(a-b) := by
    nlinarith [mul_pos (show 0 < m-2 by linarith) (show 0 < a-b by linarith)]
  exact ⟨by linarith, by linarith, by linarith⟩

/-- The selected three axes span in every frame with this Gram. -/
def square (g x y z : ℝ) : ℝ :=
  x^2+y^2+z^2 - 2*g*(x*y+y*z+z*x)

theorem span (g x y z : ℝ) (hg : 0 ≤ g) (small : 2*g < 1)
    (v : 0 < x^2+y^2+z^2) : 0 < square g x y z := by
  have h : square g x y z = (1-2*g)*(x^2+y^2+z^2)
      + g*((x-y)^2+(y-z)^2+(z-x)^2) := by unfold square; ring
  rw [h]
  exact add_pos_of_pos_of_nonneg (mul_pos (by linarith) v)
    (mul_nonneg hg (by nlinarith [sq_nonneg (x-y), sq_nonneg (y-z), sq_nonneg (z-x)]))

/-- The upper left block of the field reading identifies two shared
faces even if one response from each end was omitted. -/
theorem minor (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    -(a+b)*0 - b*a < 0 := by
  linarith [mul_pos hb ha]

/-- The mixed routing convention loses length on the third type. -/
theorem endpoint (g t : ℝ) (small : g < 1)
    (unit : t^2+(1-t)^2+2*g*t*(1-t)=1) : t=0 ∨ t=1 := by
  have h : (2*(1-g))*(t*(t-1)) = 0 := by
    linear_combination unit
  have n : 2*(1-g) ≠ 0 := by linarith
  rcases mul_eq_zero.mp ((mul_eq_zero.mp h).resolve_left n) with u|u
  · exact Or.inl u
  · exact Or.inr (by linarith)

/-- A route in either direction around the face has the same endpoint. -/
theorem circuit (u v w : ℝ) : v-u+w = w-u+v := by ring

/-- Two comparisons suffice to relate three endpoint choices. A mismatched
pair changes the measured square in opposite senses on the two paths. -/
theorem force (g a b c : ℝ) (small : g < 1)
    (side : 2*(1-g)*(a-b)^2 = 0) (loop : 2*(1-g)*(a-c)^2 = 0) :
    a=b ∧ a=c := by
  have n : 2*(1-g) ≠ 0 := by linarith
  have p := (mul_eq_zero.mp side).resolve_left n
  have q := (mul_eq_zero.mp loop).resolve_left n
  constructor <;> nlinarith

/-- Twelve equal angular samples reduce to these seven symmetrized
values on a real trigonometric polynomial of degree at most six. -/
theorem filter (a b c d e f g s : ℝ) (root : s^2=3) :
    let x0 := a+b+c+d+e+f+g
    let x1 := a+s*b/2+c/2-e/2-s*f/2-g
    let x2 := a+b/2-c/2-d-e/2+f/2+g
    let x3 := a-c+e-g
    let x4 := a-b/2-c/2+d-e/2-f/2+g
    let x5 := a-s*b/2+c/2-e/2+s*f/2-g
    let x6 := a-b+c-d+e-f+g
    73*x0/4-(12+6*s)*x1+6*x2-3*x3+2*x4-(12-6*s)*x5+3*x6/4 =
    3*(b+4*c+9*d+16*e+25*f+36*g)/2 := by
  dsimp
  linear_combination (6*f-6*b)*root

assert_no_sorry slow
assert_no_sorry span
assert_no_sorry minor
assert_no_sorry endpoint
assert_no_sorry circuit
assert_no_sorry force
assert_no_sorry filter
end ReciprocalSeamV4.Compass
