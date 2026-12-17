import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailCapacity

/-- The balanced binary input maximizes the leading information term. -/
theorem balanced (t d : ℝ) (pos : 0 ≤ d) :
    t*(1-t)*d/2 ≤ d/8 := by
  nlinarith [mul_nonneg (sq_nonneg (2*t-1)) pos]

/-- The three arguments are squared edge readings. This is sixteen
times the square of the triangle area in the same calibration. -/
def face (a b c : ℝ) := 4*a*b-(a+b-c)^2

theorem face_calibration (a b c k : ℝ) :
    face (k*a) (k*b) (k*c) = k^2*face a b c := by
  unfold face
  ring

/-- A common length multiplier cancels from the area-volume comparison. -/
theorem fixed_volume (A V a v k : ℝ)
    (ha : A = k^2*a) (hv : V = k^3*v) :
    A^3*v^2 = a^3*V^2 := by
  rw [ha,hv]
  ring

/-- A verified nondimensional shape ordering at common positive volume
forces the same ordering of physical areas. -/
theorem smaller (A B U a b x y : ℝ) (pos : 0 < U) (hx : 0 < x) (hy : 0 < y)
    (f : A^3*x^2 = a^3*U^2) (g : B^3*y^2 = b^3*U^2)
    (sh : a^3*y^2 < b^3*x^2) : A < B := by
  have h := mul_lt_mul_of_pos_right sh (sq_pos_of_pos pos)
  have h' : A^3*(x^2*y^2) < B^3*(x^2*y^2) := by
    calc
      _ = a^3*y^2*U^2 := by rw [← mul_assoc,f]; ring
      _ < b^3*x^2*U^2 := h
      _ = _ := by rw [mul_comm (x^2),← mul_assoc,g]; ring
  have z := lt_of_mul_lt_mul_right h' (mul_pos (sq_pos_of_pos hx) (sq_pos_of_pos hy)).le
  by_contra! le
  have v := mul_nonneg (sub_nonneg.mpr le)
    (show 0 ≤ A^2+A*B+B^2 by nlinarith [sq_nonneg (A+B),sq_nonneg A,sq_nonneg B])
  nlinarith

/-- Reweighting a fixed seven-letter exterior can change the average
without the loss of a single conditional letter. -/
theorem loss (p q a b : ℝ) :
    p*a-q*b = (p-q)*a + q*(a-b) := by ring

assert_no_sorry balanced
assert_no_sorry face_calibration
assert_no_sorry fixed_volume
assert_no_sorry smaller
assert_no_sorry loss

end ReciprocalSeamV4.RailCapacity
