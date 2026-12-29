import Mathlib.Tactic

/-! Durations below refer to one stationary reconstruction. The W and B
readings each use only two local events. The clock-rate conversion, shared
pilot duration and repeatable transduction are physical premises. -/
namespace OPH.OpticalRadar

/-- W measures start to return; B measures its own intervening round trip
to J. Only a duration conversion between clocks enters this comparison. -/
theorem remaining_time_difference {w₁ w₂ b₁ b₂ k start s₁ s₂ : ℝ}
    (first : w₁ = start + k*b₁ + s₁)
    (second : w₂ = start + k*b₂ + s₂) :
    (w₂ - w₁) - k*(b₂ - b₁) = s₂ - s₁ := by linarith

/-- A measured upper error on the duration residual and a positive lower
bound on the first remaining science transit are sufficient to bound
the transit-time ratio. Holding the same length and resolving reception
latency are premises of its physical speed interpretation. -/
theorem speed_ratio_budget {s₁ s₂ residual error floor r : ℝ}
    (nonnegative : 0 ≤ error) (positive : 0 < floor)
    (baseline : floor ≤ s₁) (timing : s₂ - s₁ = residual)
    (upper : residual ≤ error) (ratio : r*s₁ = s₂) :
    r ≤ 1 + error / floor := by
  have hs : 0 < s₁ := lt_of_lt_of_le positive baseline
  have product : floor*(s₂-s₁) ≤ error*s₁ := by
    calc
      floor*(s₂-s₁) ≤ floor*error :=
        mul_le_mul_of_nonneg_left (timing.trans_le upper) positive.le
      _ ≤ error*s₁ := by simpa [mul_comm] using mul_le_mul_of_nonneg_left baseline nonnegative
  have h : (r-1) ≤ error / floor := by
    apply (le_div_iff₀ positive).2
    apply (mul_le_mul_iff_left₀ hs).mp
    calc
      ((r-1)*floor)*s₁ = floor*(s₂-s₁) := by linear_combination floor*ratio
      _ ≤ error*s₁ := product
  linarith only [h]

end OPH.OpticalRadar
