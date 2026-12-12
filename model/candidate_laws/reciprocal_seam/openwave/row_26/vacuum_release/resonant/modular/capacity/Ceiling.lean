import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite entropy contrasts at one common proper volume. The physical
ceiling, calibrated area and reference reserve are inputs. -/
namespace OPH.RimCapacity

/-- The reference may fall short by d₀. The second comparison may
exceed the same ceiling by d₁. No derivative or second saturation. -/
theorem finite_gap {η C s₀ s₁ a₀ a₁ d₀ d₁ : ℝ}
    (reserve : C - (s₀ + η*a₀) ≤ d₀)
    (bound : s₁ + η*a₁ ≤ C + d₁) :
    s₁ - s₀ - d₀ - d₁ ≤ η * (a₀ - a₁) := by
  linarith

theorem finite_sign {η C s₀ s₁ a₀ a₁ d₀ d₁ : ℝ} (hη : 0 < η)
    (reserve : C - (s₀ + η*a₀) ≤ d₀)
    (bound : s₁ + η*a₁ ≤ C + d₁)
    (gain : d₀ + d₁ < s₁ - s₀) : a₁ < a₀ := by
  have pos : 0 < η * (a₀ - a₁) := by
    linarith [finite_gap reserve bound]
  exact sub_pos.mp (pos_of_mul_pos_right pos hη.le)

/-- Saturation at the reference alone gives a one-sided finite inequality. -/
theorem saturated_gap {η C s₀ s₁ a₀ a₁ : ℝ}
    (saturated : s₀ + η*a₀ = C) (bound : s₁ + η*a₁ ≤ C) :
    s₁ - s₀ ≤ η * (a₀ - a₁) := by
  linarith

/-- With equal areas the reserve and error must pay for the entire gain. -/
theorem equal_area {η C s₀ s₁ a d₀ d₁ : ℝ}
    (reserve : C - (s₀ + η*a) ≤ d₀)
    (bound : s₁ + η*a ≤ C + d₁) :
    s₁ - s₀ ≤ d₀ + d₁ := by
  linarith

/-- With equal entropy and zero slack there can be no area increase. -/
theorem equal_entropy {η C s a₀ a₁ : ℝ} (hη : 0 < η)
    (saturated : s + η*a₀ = C) (bound : s + η*a₁ ≤ C) :
    a₁ ≤ a₀ := by
  apply le_of_mul_le_mul_left _ hη
  linarith

/-- At the exact error threshold an unchanged positive area is possible.
With the same ceiling and entropy input, a smaller area is possible too. -/
theorem threshold_witness (η s a d₀ d₁ : ℝ) (hη : 0 < η) (ha : 0 < a) :
    ∃ C s₁ : ℝ, C - (s + η*a) = d₀ ∧ s₁ - s = d₀ + d₁ ∧
      s₁ + η*a = C + d₁ ∧ s₁ + η*(a/2) < C + d₁ := by
  refine ⟨s + η*a + d₀, s + d₀ + d₁, ?_, ?_, ?_, ?_⟩ <;>
    linarith [mul_pos hη ha]

assert_no_sorry finite_gap
assert_no_sorry finite_sign
assert_no_sorry saturated_gap
assert_no_sorry equal_area
assert_no_sorry equal_entropy
assert_no_sorry threshold_witness

/-- Convexity of reciprocal area. The lower estimate uses only the
reference area and the guaranteed information gain. -/
theorem radial_step {η a b g : ℝ} (hη : 0 < η) (ha : 0 < a) (hb : 0 < b)
    (gap : g ≤ η * (a - b)) :
    g / (η * a^2) ≤ 1 / b - 1 / a := by
  apply (div_le_iff₀ (mul_pos hη (pow_pos ha 2))).2
  apply gap.trans
  have h := mul_nonneg hη.le (sq_nonneg (a - b))
  field_simp
  nlinarith

/-- A quadrature for dr = dV/A at matching proper volumes. The reference
radius r may be underestimated by e₀, and the second radius R overestimated
by e₁. The decisive inequality uses no changed area. The entropy bounds,
the quadrature errors and the inverse calibration remain physical premises. -/
theorem less_volume {n : ℕ} {η e₀ e₁ r R V : ℝ}
    (w a b C s₀ s₁ d₀ d₁ : Fin n → ℝ)
    (hη : 0 < η) (hw : ∀ i, 0 ≤ w i) (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (reserve : ∀ i, C i - (s₀ i + η*a i) ≤ d₀ i)
    (bound : ∀ i, s₁ i + η*b i ≤ C i + d₁ i)
    (ref : r ≤ (∑ i, w i * (1 / a i)) + e₀)
    (survey : (∑ i, w i * (1 / b i)) ≤ R + e₁)
    (gain : e₀ + e₁ < ∑ i, w i * ((s₁ i - s₀ i - d₀ i - d₁ i) / (η * a i ^ 2)))
    (volume : ℝ → ℝ) (order : ∀ x y, 0 ≤ x → x < y → y ≤ R → volume x < volume y)
    (hr : 0 ≤ r) (matched : volume R = V) :
    r < R ∧ volume r < V := by
  have h := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    mul_le_mul_of_nonneg_left (radial_step hη (ha i) (hb i)
      (finite_gap (reserve i) (bound i))) (hw i)
  simp only [mul_sub, Finset.sum_sub_distrib] at h
  have longer : r < R := by linarith only [ref, survey, gain, h]
  exact ⟨longer, matched ▸ order r R hr longer le_rfl⟩

assert_no_sorry radial_step
assert_no_sorry less_volume
end OPH.RimCapacity
