import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CutSpeed

/-- u,v are cosine and sine of the positive half-angle. The two bands
are resolved by their opposite real frequencies except at a crossing. -/
theorem weight (u v p : ℝ) (unit : u^2 + v^2 = 1)
    (diff : u ≠ v) (even : (2*p-1)*(u^2-v^2)=1-2*u*v) :
    p*(u+v)=u := by
  apply mul_left_cancel₀ (sub_ne_zero.mpr diff)
  linear_combination (even - unit) / 2

/-- The maximal propagation slope of either pilot occurs at sin ω = 1. -/
theorem speed (s v : ℝ) (h : v^2*(1+s)=s) (hs : 0≤s) (k : s≤1) :
    2*v^2≤1 ∧ (2*v^2=1 ↔ s=1) := by
  have aux : (2*v^2-1)*(1+s)=s-1 := by linear_combination 2*h
  have pos : 0 < 1+s := by linarith
  constructor
  · by_contra! e
    linarith [mul_pos (sub_pos.mpr e) pos]
  · constructor
    · intro e
      rw [e] at aux
      linarith
    · intro e
      rw [e] at h
      linarith

/-- Odd and even parts of the two pilot readings give the real
and imaginary parts of the equal-lag product after rotation. -/
theorem product (a b x y r : ℝ) :
    a*b-(-r*x/2)*(-r*y/2)=a*b-r^2*x*y/4 ∧
    a*(-r*y/2)+b*(-r*x/2)= -r*(a*y+x*b)/2 := by
  constructor <;> ring

/-- At the doubled carrier, averaging three adjacent readings kills
the leading term and leaves a second difference. -/
theorem average (a b c : ℝ) : (-a+2*b-c)/4 = -((c-b)-(b-a))/4 := by ring

/-- The frequency split and its reverse have the same cosine factors.
The weight of the derivative pilot then drops out. -/
theorem exchange (u w : ℝ) : (2*(1-u)*w+2*u*w)/2=w := by ring

/-- An increasing signed crossing is read by interpolation. -/
theorem interpolate (x y : ℝ) (h : x<y) :
    (1-(-x/(y-x)))*x+(-x/(y-x))*y=0 := by
  have k := sub_ne_zero.mpr (ne_of_gt h)
  field_simp
  ring

/-- Equal positive and negative waits leave the first moment times the
launch centre in the half-second moment of any odd response. -/
theorem paired (n t w : ℝ) :
    ((t+n)^2*w-(t-n)^2*w)/2=t*((t+n)*w-(t-n)*w) := by ring

assert_no_sorry paired
assert_no_sorry weight
assert_no_sorry speed
assert_no_sorry product
assert_no_sorry average
assert_no_sorry exchange
assert_no_sorry interpolate
end ReciprocalSeamV4.CutSpeed
