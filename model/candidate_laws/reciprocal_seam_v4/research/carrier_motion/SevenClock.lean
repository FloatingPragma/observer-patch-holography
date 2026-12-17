import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Transfer a calibrated terminal score to a finite orbit and bound its
two quadratures. Numerical and spectral checks are in seven_clock.py. -/
namespace ReciprocalSeamV4.SevenClock

variable {I J : Type*}

/-- A score calibrated on a finite family is valid on every mixture
of the same family. Apply separately to both phase coordinates. -/
theorem calibrated (s : Finset I) (t : Finset J)
    (p : I → J → ℝ) (q : I → ℝ) (b : J → ℝ)
    (r : I → ℝ) (fit : ∀ i ∈ s, ∑ j ∈ t, p i j * b j = q i) :
    ∑ j ∈ t, (∑ i ∈ s, r i * p i j) * b j =
      ∑ i ∈ s, r i * q i := by
  simp_rw [Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i hi => by rw [← Finset.mul_sum, fit i hi]

/-- A monotone ordering can be tested on a different terminal tap. -/
theorem separate (u v x y e : ℝ)
    (low : x ≤ u + e) (high : v - e ≤ y) (gap : 2 * e < v - u) :
    x < y := by linarith

/-- The common gap is uncertain on the whole interval, as is the angle. -/
theorem duration (p e g a b : ℝ)
    (ap : 0 < a) (lo : a ≤ g) (hi : g ≤ b) (ep : 0 ≤ e)
    (pos : 0 ≤ p - e) (q : ℝ) (h : p - e ≤ q) (k : q ≤ p + e) :
    (p-e)/b ≤ q/g ∧ q/g ≤ (p+e)/a := by
  have gp := ap.trans_le lo
  have bp := gp.trans_le hi
  constructor
  · rw [div_le_div_iff₀ bp gp]
    nlinarith
  · rw [div_le_div_iff₀ gp ap]
    nlinarith

assert_no_sorry calibrated
assert_no_sorry separate
assert_no_sorry duration

end ReciprocalSeamV4.SevenClock
