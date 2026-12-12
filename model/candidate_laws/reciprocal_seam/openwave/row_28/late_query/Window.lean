import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four equal proper-duration windows of the same comoving sample.

The integrated reading law, the clock calibration and the physical
identification of the sample are hypotheses. The inference eliminates
the two amplitudes and the constant background. No journal ordering or
growing past is assumed to measure such windows. -/

namespace ReciprocalSeam.Window

noncomputable section

/-- Integrated readings on the positive-rate branch. -/
def reading (A B C r : ℝ) (j : ℕ) : ℝ :=
  A * r ^ j + B * (r⁻¹) ^ j + C

/-- Four consecutive samples, with the middle difference resolved. -/
def ratio (a b c d : ℝ) : ℝ := ((d - c) + (b - a)) / (c - b)

/-- The forecast uses only the four preceding samples. -/
def forecast (a b c d : ℝ) : ℝ :=
  d + ratio a b c d * (d - c) - (c - b)

private theorem pair {r : ℝ} (hr : 0 < r) (A B C : ℝ) (j : ℕ) :
    reading A B C r (j + 2) + reading A B C r j - 2*C =
      (r + r⁻¹) * (reading A B C r (j + 1) - C) := by
  unfold reading
  simp only [pow_add, pow_one]
  field_simp [hr.ne']
  ring

/-- No division is required for the four-window identity. -/
theorem four {r : ℝ} (hr : 0 < r) (A B C : ℝ) (j : ℕ) :
    (reading A B C r (j+3) - reading A B C r (j+2)) +
    (reading A B C r (j+1) - reading A B C r j) =
      (r + r⁻¹) * (reading A B C r (j+2) - reading A B C r (j+1)) := by
  linarith only [pair hr A B C j, pair hr A B C (j+1)]

theorem read_ratio {r : ℝ} (hr : 0 < r) (A B C : ℝ) (j : ℕ)
    (seen : reading A B C r (j+2) ≠ reading A B C r (j+1)) :
    ratio (reading A B C r j) (reading A B C r (j+1))
      (reading A B C r (j+2)) (reading A B C r (j+3)) = r + r⁻¹ := by
  exact (div_eq_iff (sub_ne_zero.mpr seen)).2 (four hr A B C j)

/-- Two positive explanations are identical or reciprocal. -/
theorem alternatives {a b c d r s : ℝ} (hr : 0 < r) (hs : 0 < s)
    (seen : c ≠ b)
    (left : (d-c)+(b-a) = (r+r⁻¹)*(c-b))
    (right : (d-c)+(b-a) = (s+s⁻¹)*(c-b)) :
    r = s ∨ r*s = 1 := by
  have eq : r+r⁻¹ = s+s⁻¹ :=
    mul_right_cancel₀ (sub_ne_zero.mpr seen) (left.symm.trans right)
  field_simp [hr.ne', hs.ne'] at eq
  have prod : (r-s)*(r*s-1) = 0 := by linarith only [eq]
  exact (mul_eq_zero.mp prod).imp sub_eq_zero.mp sub_eq_zero.mp

/-- The expanding convention fixes the branch, independently of
the nuisance amplitudes in the two explanations. -/
theorem unique {a b c d r s : ℝ} (hr : 1 ≤ r) (hs : 1 ≤ s)
    (seen : c ≠ b)
    (left : (d-c)+(b-a) = (r+r⁻¹)*(c-b))
    (right : (d-c)+(b-a) = (s+s⁻¹)*(c-b)) : r = s := by
  have rp : 0 < r := lt_of_lt_of_le zero_lt_one hr
  have sp : 0 < s := lt_of_lt_of_le zero_lt_one hs
  rcases alternatives rp sp seen left right with same | product
  · exact same
  · linarith [mul_le_mul_of_nonneg_left hs rp.le, mul_le_mul_of_nonneg_right hr sp.le]

/-- Existence for the scalar ratio equation. Fitting this equation
alone does not establish that the readings are physical volumes. -/
theorem root {k : ℝ} (hk : 2 ≤ k) :
    let r := (k + Real.sqrt (k^2 - 4)) / 2
    1 ≤ r ∧ k = r + r⁻¹ := by
  intro r
  have low : 1 ≤ r := by
    unfold r
    linarith [Real.sqrt_nonneg (k^2 - 4)]
  refine ⟨low, ?_⟩
  have rp : 0 < r := lt_of_lt_of_le zero_lt_one low
  have sq := Real.sq_sqrt (by nlinarith : 0 ≤ k^2 - 4)
  apply mul_right_cancel₀ rp.ne'
  rw [add_mul, inv_mul_cancel₀ rp.ne']
  unfold r
  linarith only [sq]

/-- Prediction without any fifth-window calibration. -/
theorem fifth {r : ℝ} (hr : 0 < r) (A B C : ℝ) (j : ℕ)
    (seen : reading A B C r (j+2) ≠ reading A B C r (j+1)) :
    forecast (reading A B C r j) (reading A B C r (j+1))
      (reading A B C r (j+2)) (reading A B C r (j+3)) =
      reading A B C r (j+4) := by
  unfold forecast
  rw [read_ratio hr A B C j seen]
  linarith only [four hr A B C (j+1)]

/-- The numerical vacuum rate requires the same calibrated proper
duration in all windows and the stated volume growth factor. -/
theorem rate {H H' Δ : ℝ} (duration : 0 < Δ)
    (same : Real.exp (3 * H * Δ) = Real.exp (3 * H' * Δ)) : H = H' := by
  have weighted := Real.exp_injective same
  linarith only [mul_right_cancel₀ duration.ne' weighted]

/-- No two different expanding rates fit one resolved four-window
comparison at the specified common duration. -/
theorem unique_rate {a b c d H G Δ : ℝ} (duration : 0 < Δ)
    (hH : 0 ≤ H) (hG : 0 ≤ G) (seen : c ≠ b)
    (left : (d-c)+(b-a) =
      (Real.exp (3*H*Δ) + (Real.exp (3*H*Δ))⁻¹)*(c-b))
    (right : (d-c)+(b-a) =
      (Real.exp (3*G*Δ) + (Real.exp (3*G*Δ))⁻¹)*(c-b)) : H = G := by
  apply rate duration
  exact unique
    (Real.one_le_exp (mul_nonneg (mul_nonneg (by norm_num) hH) duration.le))
    (Real.one_le_exp (mul_nonneg (mul_nonneg (by norm_num) hG) duration.le))
    seen left right

/-- A strict positive-rate excess distinguishes the quadratic law. -/
theorem above_two {r : ℝ} (hr : 1 < r) : 2 < r + r⁻¹ := by
  have rp := zero_lt_one.trans hr
  apply (mul_lt_mul_iff_left₀ rp).mp
  rw [add_mul, inv_mul_cancel₀ rp.ne']
  linarith only [sq_pos_of_pos (sub_pos.mpr hr)]

/-- Integrated quadratic growth in the zero-vacuum dust limit. -/
def dust (A B C j : ℝ) : ℝ := A*j^2 + B*j + C

theorem dust_second (A B C j : ℝ) :
    dust A B C (j+2) - 2*dust A B C (j+1) + dust A B C j = 2*A := by
  unfold dust
  ring

theorem dust_ratio (A B C j : ℝ)
    (seen : dust A B C (j+2) ≠ dust A B C (j+1)) :
    ratio (dust A B C j) (dust A B C (j+1))
      (dust A B C (j+2)) (dust A B C (j+3)) = 2 := by
  apply (div_eq_iff (sub_ne_zero.mpr seen)).2
  unfold dust
  ring

end

assert_no_sorry four
assert_no_sorry read_ratio
assert_no_sorry alternatives
assert_no_sorry unique
assert_no_sorry root
assert_no_sorry fifth
assert_no_sorry rate
assert_no_sorry unique_rate
assert_no_sorry above_two
assert_no_sorry dust_second
assert_no_sorry dust_ratio

end ReciprocalSeam.Window
