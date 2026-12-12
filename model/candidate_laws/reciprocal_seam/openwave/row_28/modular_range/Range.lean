import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ModularRange

/-- In inverse-power readings, doubling the modular delay eliminates its gain. -/
theorem double_delay {x y z c : ℝ}
    (first : y = x + (c-1)/2)
    (second : z = x + ((2*c^2-1)-1)/2) :
    z - x = 4*(y-x)*(1+(y-x)) := by
  rw [first, second]
  ring

/-- g = cosh distance; a and b are first and second ratios to the power -1/p. -/
theorem range_identity {a b g c : ℝ}
    (first : (1+g)*a = g+c)
    (second : (1+g)*b = g+(2*c^2-1))
    (domain : 1 ≤ g) :
    b - (2*a-1)^2 = 2*(g-1)*(a-1)^2 := by
  have one : (1+g)*(a-1) = c-1 := by linarith
  have sq : ((1+g)*(a-1))^2 = (c-1)^2 := congrArg (·^2) one
  apply mul_left_cancel₀ (show 1+g ≠ 0 by linarith)
  linarith only [first, second, sq]

theorem range_bound {a b g c : ℝ}
    (first : (1+g)*a = g+c) (second : (1+g)*b = g+(2*c^2-1))
    (domain : 1 ≤ g) : (2*a-1)^2 ≤ b := by
  have h := range_identity first second domain
  have t := mul_nonneg (sub_nonneg.mpr domain) (sq_nonneg (a-1))
  linarith only [h,t]

/-- In an attached static meridian, q=1/g and S/B = 1-q². -/
theorem area_reading {g q S B : ℝ}
    (lapse : g*q = 1) (shell : S = B*(1-q^2)) :
    g^2*S = (g^2-1)*B := by
  rw [shell]
  have h : (g*q)^2 = 1 := by rw [lapse]; ring
  have hB := congrArg (fun x => B*x) h
  linarith only [hB]

assert_no_sorry double_delay
assert_no_sorry range_identity
assert_no_sorry range_bound
assert_no_sorry area_reading

end ReciprocalSeam.ModularRange
