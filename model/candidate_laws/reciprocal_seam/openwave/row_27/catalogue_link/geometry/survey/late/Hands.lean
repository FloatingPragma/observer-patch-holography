import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Survey.Late
set_option autoImplicit false

/-- Differential projection of the electric recurrence. -/
theorem propagate (x y a b : ℝ) (h : x = (1-a)/4) (k : y = (1-b)/4) :
    2*y-x+b/6 = (1-((4/3)*b-a))/4 := by
  linarith

/-- Three consecutive windows reject a single transient of arbitrary amplitude. -/
theorem window (x y a s c : ℝ) (h : 2-c ≠ 0) :
    ((s+a*(c*y-x))-c*(s+a*y)+(s+a*x))/(2-c) = s := by
  field_simp
  ring

/-- A reciprocal link compares local gains without inputting the link strength. -/
theorem relativeGain (a b k : ℝ) (h : k ≠ 0) (p : b ≠ 0) :
    a*k / (b*k) = a/b := by
  field_simp

/-- The calibrated stationary difference and parked far voltage give total field work. -/
theorem work (v m : ℝ) :
    -5/3*v*(m/6)=(-5*v)*m/18 := by ring

assert_no_sorry work
assert_no_sorry propagate
assert_no_sorry window
assert_no_sorry relativeGain
end ReciprocalSeam.Survey.Late

namespace ReciprocalSeam.Survey.Late
set_option autoImplicit false

/-- The scalar projection after tracing the two compact face columns.
    Neither the exterior continuation nor the free age enters the readout. -/
theorem allAges (u z : ℕ → ℝ)
    (u0 : u 0 = 1) (u1 : u 1 = 1/3)
    (z0 : z 0 = 0) (z1 : z 1 = 1/6)
    (ur : ∀ k, u (k+2) = 4/3*u (k+1) - u k)
    (zr : ∀ k, z (k+2) = 2*z (k+1) - z k + u (k+1)/6)
    (n : ℕ) :
    z (n+2) - 4/3*z (n+1) + z n = 1/6 := by
  have h : ∀ k : ℕ, z k = (1-u k)/4 ∧ z (k+1) = (1-u (k+1))/4 := by
    intro k
    induction k with
    | zero =>
      change z 0 = (1-u 0)/4 ∧ z 1 = (1-u 1)/4
      constructor <;> linarith
    | succ k ih =>
      refine ⟨ih.2, ?_⟩
      change z (k+2) = (1-u (k+2))/4
      rw [ur k, zr k]
      exact propagate _ _ _ _ ih.1 ih.2
  linarith [(h n).1, (h n).2, zr n]

assert_no_sorry allAges
end ReciprocalSeam.Survey.Late
