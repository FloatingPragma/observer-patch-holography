import Mathlib

namespace ReciprocalSeam.PairEnergy

/-- The two members' independently calibrated rest and moving energies
obey their mass shells at the same momentum magnitude. The total energies
then determine the square of the rest-energy difference. -/
theorem squared_split_identity (r₁ r₂ e₁ e₂ cp : ℝ)
    (shell₁ : e₁ ^ 2 = r₁ ^ 2 + cp ^ 2) (shell₂ : e₂ ^ 2 = r₂ ^ 2 + cp ^ 2) :
    (e₁ + e₂) ^ 2 * ((e₁ + e₂) ^ 2 - (r₁ + r₂) ^ 2 - 4 * cp ^ 2) =
      (r₁ - r₂) ^ 2 * ((e₁ + e₂) ^ 2 - (r₁ + r₂) ^ 2) := by
  have hdiff : (e₁ + e₂) * (e₁ - e₂) = (r₁ + r₂) * (r₁ - r₂) := by
    linear_combination shell₁ - shell₂
  have hdif2 : (e₁ + e₂) ^ 2 * (e₁ - e₂) ^ 2 = (r₁ + r₂) ^ 2 * (r₁ - r₂) ^ 2 := by
    calc
      _ = ((e₁ + e₂) * (e₁ - e₂)) ^ 2 := by ring
      _ = ((r₁ + r₂) * (r₁ - r₂)) ^ 2 := by rw [hdiff]
      _ = _ := by ring
  have hsum : (e₁ + e₂) ^ 2 + (e₁ - e₂) ^ 2 -
      (r₁ + r₂) ^ 2 - (r₁ - r₂) ^ 2 = 4 * cp ^ 2 := by
    linear_combination 2 * shell₁ + 2 * shell₂
  linear_combination (e₁ + e₂) ^ 2 * hsum - hdif2

theorem split_from_total_energies (r₁ r₂ e₁ e₂ cp : ℝ)
    (shell₁ : e₁ ^ 2 = r₁ ^ 2 + cp ^ 2) (shell₂ : e₂ ^ 2 = r₂ ^ 2 + cp ^ 2)
    (moving : (e₁ + e₂) ^ 2 - (r₁ + r₂) ^ 2 ≠ 0) :
    (r₁ - r₂) ^ 2 =
      ((e₁ + e₂) ^ 2 * ((e₁ + e₂) ^ 2 - (r₁ + r₂) ^ 2 - 4 * cp ^ 2)) /
        ((e₁ + e₂) ^ 2 - (r₁ + r₂) ^ 2) := by
  apply (eq_div_iff moving).2
  exact (squared_split_identity r₁ r₂ e₁ e₂ cp shell₁ shell₂).symm

/-- At positive energies and equal nonzero momentum, the faster member
has smaller energy and therefore smaller rest energy. -/
theorem less_rest_of_faster (r₁ r₂ e₁ e₂ cp : ℝ)
    (hr₁ : 0 ≤ r₁) (hr₂ : 0 ≤ r₂) (he₁ : 0 < e₁) (he₂ : 0 < e₂) (momentum : 0 < cp)
    (shell₁ : e₁ ^ 2 = r₁ ^ 2 + cp ^ 2) (shell₂ : e₂ ^ 2 = r₂ ^ 2 + cp ^ 2)
    (faster : cp / e₂ < cp / e₁) : r₁ < r₂ := by
  have h : cp * e₁ < cp * e₂ := (div_lt_div_iff₀ he₂ he₁).1 faster
  have hlt : e₁ < e₂ := lt_of_mul_lt_mul_left h momentum.le
  have hsq : e₁ ^ 2 < e₂ ^ 2 := by nlinarith
  by_contra! hrest
  have : r₂ ^ 2 ≤ r₁ ^ 2 := by nlinarith
  linarith

/-- A calibration from a stationary pair by itself is unchanged by an
opposite allocation of its constituent energies. -/
theorem resting_pair_blind (r₁ r₂ offset : ℝ) :
    (r₁ + offset) + (r₂ - offset) = r₁ + r₂ := by ring

end ReciprocalSeam.PairEnergy
