import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! One affine comparison of two observers' local clocks, with a common
printed-window width w in each clock's own units. In receiver units g is
the possible spread of the unobserved transfer delay. -/
namespace OPH.ClockTrain

/-- The source stamps move within intervals of width w. The receiver stamps
do the same in their own units. The full residual range is at most
(1 + rate) * w plus the range of delays in receiver units. -/
theorem pair_fit {r w g s₁ s₂ t₁ t₂ u₁ u₂ v₁ v₂ d₁ d₂ b : ℝ}
    (hr : 0 ≤ r)
    (hu₁ : 0 ≤ u₁) (hu₂' : u₂ ≤ w)
    (hv₁' : v₁ ≤ w) (hv₂ : 0 ≤ v₂)
    (hd : d₂ - d₁ ≤ g)
    (first : t₁ + v₁ = r * (s₁ + u₁) + b + d₁)
    (second : t₂ + v₂ = r * (s₂ + u₂) + b + d₂) :
    t₂ - t₁ - r * (s₂ - s₁) ≤ (1 + r) * w + g := by
  have hx := mul_nonneg hr (show 0 ≤ w - u₂ + u₁ by linarith)
  nlinarith only [hx, hv₂, hv₁', first, second, hd]

/-- Tickets at ranks 1, 4 and 8. Their sender gaps are 9 and 12 credits.
The recipient gaps are 5 and 13. pair_fit applies in either order. -/
theorem constant_delay_window {r w : ℝ} (hr : 0 ≤ r)
    (early : 9*r - 5 ≤ (1+r)*w) (late : 13 - 12*r ≤ (1+r)*w) :
    (19:ℝ)/13 ≤ w := by
  by_contra! h
  have strict := mul_lt_mul_of_pos_left h (show 0 < 1+r by linarith)
  linarith

theorem one_tick_delay_spread {r g : ℝ}
    (early : 9*r - 5 ≤ (1+r) + g) (late : 13 - 12*r ≤ (1+r) + g) :
    (6:ℝ)/7 ≤ g := by linarith

end OPH.ClockTrain
