import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Two interior bearings on the calibrated half-exchange branch. -/
namespace ReciprocalSeam.PulseBearings
set_option autoImplicit false

/-- Inverse tangents U and V from ±X recover the transverse
cotangent and inverse stereographic radius simultaneously. -/
theorem two_turns {c s b U V : ℝ} (h : b ≠ 0)
    (first : U * (b*s) = 3-b*c)
    (second : V * (b*s) = 3+b*c) :
    (V-U)/2 * s = c ∧ (V+U)/2 * (b*s) = 3 := by
  constructor
  · apply mul_left_cancel₀ h
    linear_combination (second - first) / 2
  · linear_combination (second + first) / 2

/-- Two real solutions with the same cotangent and positive sine
agree in both components. -/
theorem same_angle {c d s t k : ℝ}
    (hs : 0 < s) (ht : 0 < t)
    (first : c^2+s^2=1) (second : d^2+t^2=1)
    (x : c=k*s) (y : d=k*t) : s=t ∧ c=d := by
  subst c d
  have pos : 0 < k^2+1 := by nlinarith [sq_nonneg k]
  have sq : s^2=t^2 := by
    apply mul_left_cancel₀ pos.ne'
    linear_combination first - second
  have eq : s=t := by nlinarith
  rw [eq]
  exact ⟨rfl,rfl⟩

/-- Given the inverse tangent sum, the reference return forces the radius. -/
theorem radial {b s L : ℝ} (first : L*(b*s) = 3)
    (second : L*s = 9) : b=1/3 ∧ 2*b/(1+b^2)=3/5 := by
  have hb : b=1/3 := by
    linear_combination (first - b*second)/9
  rw [hb]
  constructor
  · rfl
  · norm_num

/-- A measured proper area at an interior shell suffices for the scale.
The area is for an angular sector on the supported round shell. -/
theorem one_face {A outer K y2 R2 p : ℝ} (sphere : K*R2=1)
    (depth : 25*y2=9*R2) (face : 5*A=p*y2) (horizon : outer=4*p*R2) :
    500*A=9*outer ∧ 125*(3*K)*A=27*p := by
  constructor
  · linear_combination 100*face + 4*p*depth - 9*horizon
  · linear_combination 75*K*face + 3*K*p*depth + 27*p*sphere

assert_no_sorry two_turns
assert_no_sorry same_angle
assert_no_sorry radial
assert_no_sorry one_face
end ReciprocalSeam.PulseBearings
