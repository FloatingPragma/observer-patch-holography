import Mathlib.Analysis.Complex.Exponential
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Finite phase cancellation for a signed visit, conditional on the
linear translation of the Heisenberg electric readings.
-/
namespace ReciprocalSeam.OW23.Pulse

open Complex Finset

/-- Successive responses to an outward and a return write telescope. -/
theorem cancel_writes (p : ℕ → ℝ) (initial : p 0 = 0) (n : ℕ) :
    ∑ j ∈ range n, (p (j+1) - p j) = p n := by
  rw [Finset.sum_range_sub, initial, sub_zero]

/-- A pulse price measured in arbitrary common units. -/
theorem crossed (a q E d : ℝ) :
    a*((E+d+q)^2 - (E+d)^2) - a*((E+q)^2-E^2) =
      2*a*(q*d) := by ring

/-- A common fringe at each wait can be arbitrary and differ at
the two appointments. A constant visitor offset also cancels. -/
theorem compare (v w z : ℂ) (hv : v ≠ 0) (hw : w ≠ 0) (hz : z ≠ 0)
    (s : ℂ) :
    ((v * z * exp s) / v) / ((w * z) / w) = exp s := by
  field_simp

end ReciprocalSeam.OW23.Pulse
