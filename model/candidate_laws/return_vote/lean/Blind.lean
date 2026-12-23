import EventAlgebra.OperationalBornBridge

/-! A single screen, one fixed detector domain, two preparations.
The blind reader may use a different randomized rule for every event.
Its rule for that event must be the same at both inputs. -/

namespace ReturnForecast
open EventAlgebra
open scoped BigOperators

variable {Y C : Type} {Ω : C → Type} [Fintype Y]
    [∀ c, Fintype (Ω c)]

/-- The common parent mass lower bounds the sum of the two error probabilities. -/
theorem blind_cost (p q f : Y → ℝ) (hf : ∀ y, f y ∈ Set.Icc (0 : ℝ) 1) :
    (∑ y, min (p y) (q y)) ≤
      (∑ y, p y * (1 - f y)) + (∑ y, q y * f y) := by
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun y _ => ?_
  have ha := mul_le_mul_of_nonneg_right (min_le_left (p y) (q y)) (sub_nonneg.mpr (hf y).2)
  have hb := mul_le_mul_of_nonneg_right (min_le_right (p y) (q y)) (hf y).1
  linarith

/-- A represented target predicts less error than every common-journal reader.
The only OPH hypothesis invoked to force an event for the target is O2. -/
theorem missing_target {d : ℕ}
    (W₁ W₂ : CompleteRecordWeights C Ω)
    (R : CompleteRecordEffects d C Ω) (p q : Y → ℝ)
    (reader : ∀ c (S : Finset (Ω c)), ∃ f : Y → ℝ,
      (∀ y, f y ∈ Set.Icc (0 : ℝ) 1) ∧
      1 - recordEventWeight W₁ c S = ∑ y, p y * (1 - f y) ∧
      recordEventWeight W₂ c S = ∑ y, q y * f y)
    (upper : ℝ) (gap : upper < ∑ y, min (p y) (q y))
    (E : Matrix (Fin d) (Fin d) ℂ) (he : IsEffect E)
    (calibration : ∀ c (S : Finset (Ω c)), recordEventEffect R c S = E →
      1 - recordEventWeight W₁ c S + recordEventWeight W₂ c S ≤ upper) :
    ¬ OperationalEffectQuotient W₁ R := by
  intro Q
  obtain ⟨⟨c, S⟩, h⟩ := Q.realizes he
  obtain ⟨f, hf, left, right⟩ := reader c S
  have cost := blind_cost p q f hf
  rw [← left, ← right] at cost
  exact (not_le_of_gt gap) (cost.trans (calibration c S h))

#print axioms blind_cost
#print axioms missing_target
end ReturnForecast
