import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.NormNum

namespace OPH.FirstTick

/-- The two moving radar directions have the same proper square.
The null timings are supplied bench inputs, not readings inferred
from a native relay appointment or a fitted Level 1 chart. -/
theorem moving_square :
    (63/250 : ℚ) * (567/250) = (189/250)^2 := by norm_num

theorem equal_station_time :
    ((63/250 : ℚ) + 567/250)/2 = 63/50 := by norm_num

theorem threshold_separation :
    (1 : ℚ) + 1/8 < 63/50 ∧ 189/250 < 1 - 1/8 := by norm_num

/-- An instrument reading only total programmed exposure and the
commuting hand phase cannot send opposite bits for two identical
values of both inputs. An independently qualified interval would
have to come from another input. -/
theorem equal_exposure_phase_collision
    {Exposure Phase : Type*} (read : Exposure → Phase → Bool)
    (exposure₁ exposure₂ : Exposure) (phase₁ phase₂ : Phase)
    (he : exposure₁ = exposure₂) (hp : phase₁ = phase₂) :
    ¬ (read exposure₁ phase₁ = true ∧ read exposure₂ phase₂ = false) := by
  rw [he, hp]
  intro h
  exact Bool.noConfusion (h.1.symm.trans h.2)

end OPH.FirstTick
