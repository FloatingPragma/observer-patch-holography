import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Finite identities for the three-return detector and the two-moving-line inference.
The finite port spectrum, the aperture and the physical action calibration are separate
premises. The squared quantities below are for the ideal chord law. -/
namespace ReciprocalSeam.ObserverRestGap

/-- A two-line precession about any unit Bloch axis gives the same sum of returns. -/
theorem three_returns (x y z c : ℝ) (unit : x^2 + y^2 + z^2 = 1) :
    (1 - (1-c)*(1-x^2)/2) + (1 - (1-c)*(1-y^2)/2) +
      (1 - (1-c)*(1-z^2)/2) = 2 + c := by
  linear_combination (1-c)/2 * unit

/-- The squared half-gap at any chord coordinate follows from two moving
readings, independent of their slope. At zero this gives the rest intercept. -/
theorem predict (a b x₁ x₂ x : ℝ) :
    (x₂-x)*(a+b*x₁) + (x-x₁)*(a+b*x₂) = (x₂-x₁)*(a+b*x) := by
  ring

/-- Two distinct moving readings fix the intercept within this class. -/
theorem same_intercept (a b a' b' x₁ x₂ : ℝ) (hx : x₂ ≠ x₁)
    (one : a+b*x₁ = a'+b'*x₁) (two : a+b*x₂ = a'+b'*x₂) : a = a' := by
  have h : (x₂-x₁)*(b-b') = 0 := by linear_combination two - one
  have same : b-b' = 0 := (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hx)
  have hb : b = b' := sub_eq_zero.mp same
  rw [hb] at one
  linarith

/-- Adding the same energy to both lines changes no return beat. -/
theorem common_offset (hi lo offset : ℝ) : (hi+offset)-(lo+offset) = hi-lo := by ring

end ReciprocalSeam.ObserverRestGap
