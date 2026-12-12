import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW04.ElectricCount

theorem bracket {s n t u : ℝ} (hn : 0 < n-u) (ht : u < t)
    (number : s * u - 1 ≤ s * n - 13)
    (comparison : (s * t - 1/2) - (s * u - 1) ≤ 1) :
    12 / (n-u) ≤ s ∧ s ≤ (1/2) / (t-u) := by
  constructor
  · exact (div_le_iff₀ hn).mpr (by linarith)
  · exact (le_div_iff₀ (sub_pos.mpr ht)).mpr (by linarith)

theorem exclusive {N S T p p₁ p₂ s₁ s₂ t₂ n₂ : ℝ}
    (one : p ≤ s₁) (oneWeight : p ≤ p₁)
    (positive : 0 ≤ t₂) (multiple : t₂ - s₂ ≤ p₂)
    (cost : 2*p₂ ≤ n₂) (number : N = p₁ + n₂)
    (selected : S = s₁ + s₂) (target : T = 2*p + t₂) :
    2*T - 2*S - N ≤ p ∧ p ≤ T/2 := by
  constructor <;> linarith

theorem noBridge {σ d u p : ℝ}
    (h : 0 < d) (cost : 2*d ≤ u) (cap : σ*d ≤ 1/2)
    (bound : 14 + σ*(2*d-u) ≤ p) : 15 - u/(2*d) ≤ p := by
  rw [sub_le_comm]
  apply (le_div_iff₀ (by linarith : 0 < 2*d)).mpr
  linarith only [mul_le_mul_of_nonneg_left bound h.le,
    mul_nonneg (sub_nonneg.mpr cost) (sub_nonneg.mpr cap)]

theorem calibrated {N S T p : ℝ} (n : N ≤ 1007172/1000000)
    (s : S ≤ 1003302/1000000) (t : 1993058/1000000 ≤ T)
    (bound : 2*T - 2*S - N ≤ p) : 9723/10000 < p := by
  linarith

assert_no_sorry bracket
assert_no_sorry exclusive
assert_no_sorry noBridge
assert_no_sorry calibrated
end ReciprocalSeam.OW04.ElectricCount
