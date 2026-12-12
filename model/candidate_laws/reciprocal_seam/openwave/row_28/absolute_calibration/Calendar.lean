import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
A counter constrains x = h² for a single step. On the regular optical
branch allow m steps per tick. Write y for the squared tick duration in
Planck times, d for the squared face spacing in Planck lengths, p for the
proper area per owner in Planck areas and r for √3. The proper/optical
area ratio u is an independent physical input.
-/

namespace ReciprocalSeam.AbsoluteCalibration

theorem transfer {p r u d y m x : ℝ}
    (area : p = u * r * d / 4)
    (speed : y = m^2 * x * (3/2) * d) :
    u*r*y = 6*x*p*m^2 := by
  rw [area, speed]
  ring

/-- A signed change of minus 111111 with up to half a division of rounding. -/
theorem response {x : ℝ}
    (lo : -111111.5 ≤ -1000000*x) (hi : -1000000*x ≤ -111110.5) :
    0.1111105 ≤ x ∧ x ≤ 0.1111115 := by
  constructor <;> linarith

/-- For one step per tick, the product of the proper/optical area ratio
and squared tick duration must be in this interval. -/
theorem calibration {x p r z : ℝ}
    (pulse : 0.1111105 ≤ x ∧ x ≤ 0.1111115)
    (pixel : 1.63096 ≤ p ∧ p ≤ 1.63098)
    (root : 1.73205 ≤ r ∧ r ≤ 1.73206)
    (same : r*z = 6*x*p) :
    0.6277 < z ∧ z < 0.6278 := by
  have lo := mul_le_mul pulse.1 pixel.1 (by norm_num) (by linarith [pulse.1])
  have hi := mul_le_mul pulse.2 pixel.2 (by linarith [pixel.1]) (by norm_num)
  have hr : 0 ≤ r := by linarith [root.1]
  constructor
  · by_contra! h
    linarith [mul_le_mul_of_nonneg_left h hr, root.2]
  · by_contra! h
    linarith [mul_le_mul_of_nonneg_left h hr, root.1]

/-- Even allowing any fixed positive integer number of steps per record,
the measured coefficient rules out both y = 1 and y = p at u = 1.
Nonuniform calendars and other metric identifications are outside this test. -/
theorem calendars {z p y : ℝ} (m : ℕ) (hm : 1 ≤ m)
    (cell : 1.63096 ≤ p ∧ p ≤ 1.63098)
    (band : 0.6277 < z ∧ z < 0.6278)
    (clock : y = z * (m : ℝ)^2) :
    y ≠ 1 ∧ y ≠ p := by
  rcases eq_or_lt_of_le hm with h | h
  · rw [← h] at clock
    norm_num at clock
    constructor <;> linarith [band.2, cell.1]
  · have two : (2 : ℝ) ≤ m := by exact_mod_cast (show 2 ≤ m from h)
    have four : (4 : ℝ) ≤ (m : ℝ)^2 := by nlinarith
    have floor := mul_le_mul_of_nonneg_left four (by linarith [band.1] : 0 ≤ z)
    constructor <;> linarith [cell.2, band.1]

/-- At fixed local meter and clock the transformation to four times as
many cells preserves both equations if the area ratio can vary. -/
theorem refinement (n p u r y x m : ℝ) (local_reading : u*r*y = 6*x*p*m^2) :
    (4*n)*(p/4) = n*p ∧ (u/4)*r*y = 6*x*(p/4)*m^2 := by
  constructor
  · ring
  · linarith only [local_reading]

end ReciprocalSeam.AbsoluteCalibration
