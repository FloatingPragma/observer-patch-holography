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
end OPH.RimCapacity
