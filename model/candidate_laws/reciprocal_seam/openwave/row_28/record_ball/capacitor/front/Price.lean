import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Scalar implications for the timed radial work comparison. Matching travel
integrals supplies three interior crossings with (1/3 - v)^2. The IVT,
the derivative sign and the integrated width bound are external inputs.
-/
namespace ReciprocalSeam.RecordBall.Capacitor.Front
set_option autoImplicit false

/-- The upper bounds on the three root distances give 6 + 12 + 30. -/
theorem product_bound {x y z : ℝ}
    (hx : 0 < x ∧ x < 1/6) (hy : 0 < y ∧ y < 1/12)
    (hz : 0 < z ∧ z < 1/30) :
    48*x*y*z ≤ y*z + x*z + x*y := by
  have a := mul_le_mul_of_nonneg_right hx.2.le (mul_pos hy.1 hz.1).le
  have b := mul_le_mul_of_nonneg_right hy.2.le (mul_pos hx.1 hz.1).le
  have c := mul_le_mul_of_nonneg_right hz.2.le (mul_pos hx.1 hy.1).le
  linarith only [a, b, c]

/-- First port. P - P₀ has leading coefficient η and roots r,s,t.
The slope hypothesis is the derivative of this factored cubic at b. -/
theorem first_bound {r s t η a b : ℝ}
    (hr : 0 < r ∧ r < 1/12) (hs : 1/12 < s ∧ s < 2/15)
    (ht : 2/15 < t ∧ t < 1/6) (positive : 0 < η)
    (end₃ : a = 1/6) (wide : a + 1/15 < b)
    (slope : 2*(b-1/3) + η*((b-s)*(b-t)+(b-r)*(b-t)+(b-r)*(b-s)) < 0) :
    η*(a-r)*(a-s)*(a-t) < 1/240 := by
  have bound : η*((b-s)*(b-t)+(b-r)*(b-t)+(b-r)*(b-s)) < 1/5 := by
    linarith only [slope, wide, end₃]
  have est := product_bound (x := a-r) (y := a-s) (z := a-t)
    (by constructor <;> linarith) (by constructor <;> linarith)
    (by constructor <;> linarith)
  have inc : ∀ u v : ℝ, u < a → v < a → (a-u)*(a-v) ≤ (b-u)*(b-v) :=
    fun u v hu hv => mul_le_mul (by linarith) (by linarith) (by linarith) (by linarith)
  have cmp := add_le_add (add_le_add (inc s t (by linarith) (by linarith))
    (inc r t (by linarith) (by linarith))) (inc r s (by linarith) (by linarith))
  linarith only [bound, mul_le_mul_of_nonneg_left (est.trans cmp) positive.le]

theorem first_port {r s t η a b : ℝ} {P : ℝ → ℝ}
    (hr : 0 < r ∧ r < 1/12) (hs : 1/12 < s ∧ s < 2/15)
    (ht : 2/15 < t ∧ t < 1/6) (positive : 0 < η)
    (end₃ : a = 1/6) (wide : a + 1/15 < b)
    (factored : P a = (1/3-a)^2 + η*(a-r)*(a-s)*(a-t))
    (slope : 2*(b-1/3) + η*((b-s)*(b-t)+(b-r)*(b-t)+(b-r)*(b-s)) < 0)
    (duration : b-a ≤ 2*P a) : False := by
  have h := first_bound hr hs ht positive end₃ wide slope
  rw [end₃] at factored h
  have upper : 2*P (1/6) < 23/360 := by linarith only [factored, h]
  rw [end₃] at duration wide
  linarith only [duration, wide, upper]

theorem second_port {b : ℝ} (wide : 127/420 + 1/15 < b)
    (ceiling : b ≤ 94/255) : False := by
  linarith

/-- Evaluate the cubic at its inverse-radius origin and the clock station. -/
theorem calibration {P : ℝ → ℝ} {α q M Λ b v₀ vH : ℝ}
    (scale : b = α/q) (gain : 0 < α) (clock : 0 < q) (order : vH < v₀)
    (law : ∀ v, P v = b*(v₀-v)^2 - 2*M*α*b*(v₀-v)^3 - Λ/(3*α*q))
    (home : P vH = b*q^2*(v₀-vH)^2) :
    Λ = -3*P v₀*P vH/(v₀-vH)^2 := by
  have gap := sub_pos.mpr order
  rw [law v₀, home, scale, sub_self]
  field_simp
  ring

assert_no_sorry product_bound
assert_no_sorry first_bound
assert_no_sorry first_port
assert_no_sorry second_port
assert_no_sorry calibration
end ReciprocalSeam.RecordBall.Capacitor.Front
