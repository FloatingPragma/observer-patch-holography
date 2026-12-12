import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Scalar implications of the low-frequency propagation test.
The clock is the mean phase, the centre is read with the same angle weights.
The full geometric and wave hypotheses are recorded in NOTE.md. -/
namespace ReciprocalSeam.WaveRelease
set_option autoImplicit false

/-- For a general perturbation (a I + b N ⊗ N)/R, s is the radial
coefficient, u the mean squared radial direction, and v the crossing
normal rate. Both the density and the direction walk during release. -/
theorem motion (a b u v t d : ℝ)
    (normal : v = -(a+b*u))
    (walk : t = 2*(-(a+b)*u+b*(1-u)))
    (readout : d = t-v) :
    d = a+2*b-(2*a+3*b)*u := by linarith

/-- Eliminate the angular preparation. C is the loss of clock rate,
M the spatial mass and D the inward centroid acceleration coefficient. -/
theorem residual (a u C M D : ℝ)
    (clock : C = a*(1+2*u)) (ruler : M = 3*a-C)
    (motion : D = a*(5-8*u)) :
    2*(D-C)-5*(M-C) = 3*a := by
  linear_combination 2*motion-5*ruler+8*clock

theorem lowerBound (a u C M D e : ℝ)
    (clock : C = a*(1+2*u)) (ruler : M = 3*a-C)
    (motion : D = a*(5-8*u))
    (rate : D-C ≤ e) (rim : -e ≤ M-C) : 3*a ≤ 7*e := by
  linarith [residual a u C M D clock ruler motion]

/-- No optical lapse can rescue both readings by changing weights of
the standing arms, even though either comparison alone can pass. -/
theorem exact (a u C M D : ℝ)
    (clock : C = a*(1+2*u)) (ruler : M = 3*a-C)
    (motion : D = a*(5-8*u))
    (geo : D = C) (vacuum : C = M) : a = 0 := by
  linarith [residual a u C M D clock ruler motion]

/-- When the weights are isotropic a pure comparison of motion
and spatial mass misses the discrepancy. -/
theorem isotropic (a C M D : ℝ)
    (clock : C = a*(1+2*(1/2))) (ruler : M = 3*a-C)
    (motion : D = a*(5-8*(1/2))) :
    D = M ∧ C = 2*D := by constructor <;> linarith

assert_no_sorry motion
assert_no_sorry residual
assert_no_sorry lowerBound
assert_no_sorry exact
assert_no_sorry isotropic
end ReciprocalSeam.WaveRelease

namespace ReciprocalSeam.WaveRelease
set_option autoImplicit false

/-- Lengths per unit amplitude. L = atanh s. Compare with a chord
at equal measured circumference, timed by one endpoint clock. -/
theorem chord (s L C : ℝ) :
    (6*L - 4*s) + 2*s*(C-1) - 2*s*C = 6*(L-s) := by ring

/-- Lapse and spatial mass in a pressure-free completion. -/
theorem completion (a C M : ℝ) (ruler : M = 3*a-C) (vacuum : M = C) :
    2*C = 3*a ∧ 2*M = 3*a := by constructor <;> linarith

assert_no_sorry chord
assert_no_sorry completion
end ReciprocalSeam.WaveRelease
