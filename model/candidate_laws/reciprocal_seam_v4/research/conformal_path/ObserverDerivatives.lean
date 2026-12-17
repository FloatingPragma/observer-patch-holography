import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite algebra in Sections 24 and 25. The spectral theorem,
the oscillator estimates, and the distributional limit are analytic. -/
namespace ReciprocalSeamV4.ObserverDerivatives

/-- On a cut of energy s, apply the recorded inequality successively
to all directional derivatives of a word. -/
theorem band_power (a : ℕ → ℝ) (s m : ℝ) (cut : 0 ≤ s^2 - m^2)
    (one : ∀ j, a (j+1) + m^2 * a j ≤ s^2 * a j) (n : ℕ) :
    a n ≤ (s^2 - m^2)^n * a 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ']
    have step : a (n+1) ≤ (s^2-m^2) * a n := by linarith [one n]
    rw [mul_assoc]
    exact step.trans (mul_le_mul_of_nonneg_left ih cut)

/-- A positive-measure piece above the directional bound cannot obey all
the power estimates. Here the squared ratio of bounds is at least 1+d. -/
theorem power_growth (d : ℝ) (pos : 0 ≤ d) (n : ℕ) :
    1 + (n:ℝ)*d ≤ (1+d)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have h := mul_le_mul_of_nonneg_right ih (show 0 ≤ 1+d by linarith)
    nlinarith [mul_nonneg (show (0:ℝ) ≤ n by exact Nat.cast_nonneg n) (sq_nonneg d)]

/-- In the sum over omitted slots f i = 0 if i occurs in the monomial
and 1 otherwise. The resulting product retains exactly full coverage. -/
theorem occupied {ι : Type*} [DecidableEq ι] (s : Finset ι) (f : ι → ℝ) :
    (∑ t ∈ s.powerset, (-1:ℝ)^t.card * ∏ i ∈ t, f i) =
    ∏ i ∈ s, (1 - f i) := by
  simpa using (Finset.prod_sub (fun _ => (1:ℝ)) f s).symm

/-- Inner-product error with unit exact vectors. -/
theorem half_shifts (a b r : ℝ) (first : a ≤ r) (second : b ≤ (1+r)*r) :
    a+b ≤ 2*r + r^2 := by linarith

/-- Distance and transfer checks for the normalized B3 square. -/
theorem cone_control :
    (72:ℚ) - (8 + 16 + 16) = 32 ∧ (72:ℚ) - 4*(8+16+16) = -88 ∧
    (1 / (1+(1/2)^2)^4:ℚ) = 256/625 ∧ (1 / (1+1^2)^4:ℚ) = 1/16 := by
  norm_num

assert_no_sorry band_power
assert_no_sorry power_growth
assert_no_sorry occupied
assert_no_sorry half_shifts
assert_no_sorry cone_control
end ReciprocalSeamV4.ObserverDerivatives
