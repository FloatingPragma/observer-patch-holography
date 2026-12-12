import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Scalar reductions for stationary echoes. The metric, proper-time
calibration and propagation assumptions are inputs. -/

namespace ReciprocalSeam.LapseLine

/-- Difference of home readings over a changed remote wait. -/
theorem echo_ratio (home remote length wait delayed prompt : ℝ)
    (h : 0 < home) (r : 0 < remote) (w : 0 < wait)
    (a : delayed = (2 * length + wait) / home)
    (b : prompt = (2 * length) / home) :
    (delayed - prompt) / (wait / remote) = remote / home := by
  rw [a, b]
  field_simp
  ring

/-- The first two independent inverse lapses fix the curvature statistic.
The third tests it. -/
theorem recurrence (C S t left right next : ℝ) (unit : C^2 - S^2 = 1)
    (a : left = C - t*S) (b : right = C + t*S)
    (c : next = C^2 + S^2 + t*(2*C*S)) :
    (left+right)/2 = C ∧ next = (left+right)*right - 1 := by
  rw [a,b,c]
  constructor
  · ring
  · nlinarith

/-- Stationary optical rate includes the acceleration of the receiver. -/
theorem support (rate vacuum along normal : ℝ)
    (rel : rate^2 = vacuum^2 + along^2 + normal^2) :
    vacuum^2 ≤ rate^2 - along^2 := by
  linarith [sq_nonneg normal]

/-- Restrict to collinear clocks. Moving a squared rate between the
vacuum and transverse support leaves the same optical rate. -/
theorem ambiguity (k vx vy ax ay t : ℝ) (h : k^2 = vx^2 + t^2 + ax^2)
    (eqv : vx^2 + ax^2 = vy^2 + ay^2) :
    k^2 = vy^2 + t^2 + ay^2 := by
  linarith

/-- At k=1/2 these rational lower and upper bounds already contradict. -/
theorem midpoint_gap (z : ℝ)
    (low : 1 + ((1/2:ℝ) * (99/100))^2/2 ≤ z)
    (high : z ≤ (101/100:ℝ)/(1 - 1/2 * (1/5))) : False := by
  linarith

/-- Put u=A+E and r=R in the tangent space at B. Cauchy bounds (u·r)^2
by ‖u‖², equal to 2+2*(A·E) because all directions are unit. -/
theorem cannot_turn (ra re ae : ℝ)
    (first : 1 + ra ≤ 1/10) (second : 1 + re ≤ 1/10)
    (apart : 2/5 ≤ 1 - ae)
    (inner : (ra + re)^2 ≤ 2 + 2 * ae) : False := by
  nlinarith [sq_nonneg (ra + re + (9/5:ℝ))]

end ReciprocalSeam.LapseLine
