import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Readings from last-hop charge transfers. Reachability, probability
and the identification with an observer horizon are separate premises. -/
namespace ReciprocalSeam.ChargeRoutes

theorem exchange (e q r : ℤ) :
    (e + (q-r))-e = q-r ∧ e + (q-r) + (r-q) = e := by
  constructor <;> ring

/-- One common reference is enough. The ordered measurements determine
each charge given their sum, even if the reference itself is private. -/
theorem recover (s : ℝ) (positive : 0 < s)
    (q r home other total : ℝ)
    (first : q-home = r-other)
    (all_readings : total-s*home = total-s*other) :
    q=r := by
  have h : s*(home-other) = 0 := by linarith
  have hh := (mul_eq_zero.mp h).resolve_left (ne_of_gt positive)
  linarith

/-- Bounding the area of the planar image by the product of box widths. -/
theorem widths {w h length : ℝ} (tv : 4*w^2 + 4*h^2 ≤ length^2) :
    w*h ≤ length^2/8 := by linarith [sq_nonneg (w-h)]

/-- Conservative charge information in the majority component. -/
theorem charge_info {n m s u : ℝ} (pos : 0 < n) (giant : 93*n ≤ 100*m)
    (loads : 7*m ≤ 10*s) (rare : s ≤ 3*u) :
    (5108/10000)*s + (10986/10000)*u > 57*n/100 := by linarith

set_option exponentiation.threshold 512 in
theorem upper_units :
    (314160/100000:ℝ) * (299792458 * 30856775814913673000)^2 <
      (124545/100) * ((20*4^202) * (1616255/10^41)^2) := by
  norm_num

/-- product is the normalized area and vacuum-clock implication, in
km/s/Mpc. A rate below the ceiling rules out either of the shorter rulers
once the projected product is at least 8113. -/
theorem ruler {H σ r : ℝ} (h : 0 ≤ H) (s : 56/100 ≤ σ)
    (product : H^2*σ < 124545/100)
    (distance : 8113 ≤ H*r) : H < 4716/100 ∧ 172 < r := by
  have a : H < 4716/100 := by
    by_contra! e
    have b := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 4716/100) e 2
    have t := mul_le_mul_of_nonneg_left s (sq_nonneg H)
    linarith only [b,t,product]
  refine ⟨a, ?_⟩
  by_contra! c
  linarith only [distance, mul_le_mul_of_nonneg_left c h, a]

end ReciprocalSeam.ChargeRoutes
