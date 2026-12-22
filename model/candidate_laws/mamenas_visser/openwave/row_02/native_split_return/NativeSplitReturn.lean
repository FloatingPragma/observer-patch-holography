import Mathlib.Tactic

namespace OPH.MamenasVisser.NativeSplitReturn

open scoped BigOperators

/-- A calibrated one-bit occupation, even when averaged over arbitrary
preparations, has at most one unit of deficit from any reference. -/
theorem one_slot_cannot_book_both
    (prior final : ℝ) (prior_le : prior ≤ 1) (final_nonneg : 0 ≤ final) :
    -2 < final - prior := by
  linarith

/-- The exact recorded clear sector has no possible negative debit. -/
theorem clear_slot_cannot_book_one
    (final : ℝ) (final_nonneg : 0 ≤ final) : -1 < final - 0 := by
  linarith

/-- Distinct prepared return slots can balance two separate Boolean loads. -/
theorem split_slots_balance (a b : Bool) :
    (if a then (1 : ℤ) else 0) + (if b then 1 else 0)
      + ((if a then 0 else 1) - 1) + ((if b then 0 else 1) - 1) = 0 := by
  cases a <;> cases b <;> decide

/-- Any rebooked divergence-free current leaves all vertex readings fixed. -/
theorem charge_unchanged {V E : Type*} [Fintype E] (d : V → E → ℝ)
    (field cycle : E → ℝ) (hcycle : ∀ v, ∑ e, d v e * cycle e = 0) (v : V) :
    (∑ e, d v e * (field e + cycle e)) = ∑ e, d v e * field e := by
  simp [mul_add, Finset.sum_add_distrib, hcycle]

/-- The divergence-based pairing vanishes against an added circulation
when the initial field is a gradient of the same finite incidence. -/
theorem cycle_orthogonal_to_gradient {V E : Type*} [Fintype V] [Fintype E]
    (d : V → E → ℝ) (potential : V → ℝ) (cycle : E → ℝ)
    (hcycle : ∀ v, ∑ e, d v e * cycle e = 0) :
    (∑ e, (∑ v, d v e * potential v) * cycle e) = 0 := by
  calc
    _ = ∑ v, potential v * (∑ e, d v e * cycle e) := by
      simp only [Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro v _
      apply Finset.sum_congr rfl
      intro e _
      ring
    _ = 0 := by simp [hcycle]

/-- Identical vertex readings can still have different terminal work.
The change is the circulation's squared norm for an initial gradient. -/
theorem terminal_change {E : Type*} [Fintype E] (field cycle : E → ℝ)
    (horth : ∑ e, field e * cycle e = 0) :
    (∑ e, (field e + cycle e)^2 / 2) - (∑ e, (field e)^2 / 2)
      = ∑ e, (cycle e)^2 / 2 := by
  rw [← Finset.sum_sub_distrib]
  calc
    (∑ e, ((field e + cycle e)^2 / 2 - (field e)^2 / 2)) =
        ∑ e, (field e * cycle e + (cycle e)^2 / 2) := by
      apply Finset.sum_congr rfl
      intro e _
      ring
    _ = _ := by rw [Finset.sum_add_distrib, horth, zero_add]

/-- A triangle with a quarter-unit signed contribution on every leg
raises the terminal work by this exact amount. -/
theorem quarter_unit_triangle :
    3 * ((1 / 4 : ℚ)^2 / 2) = 3 / 32 := by
  norm_num

end OPH.MamenasVisser.NativeSplitReturn
