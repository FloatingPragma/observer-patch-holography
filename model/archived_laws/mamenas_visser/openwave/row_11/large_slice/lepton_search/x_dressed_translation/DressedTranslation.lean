import Mathlib.Tactic

namespace OPH.MamenasVisser.DressedTranslation

/-- A sharp forward read advances the address, with an electric winding
increment upon return to the starting address. -/
def step (word : ℤ × Fin 3) : ℤ × Fin 3 :=
  if word.2 = 2 then (word.1 + 1, 0) else (word.1, word.2 + 1)

theorem complete_return (w : ℤ) (address : Fin 3) :
    step (step (step (w, address))) = (w + 1, address) := by
  fin_cases address <;> simp [step, show (0 : Fin 3) + 1 = 1 by decide,
    show (1 : Fin 3) + 1 = 2 by decide]

/-- An address-only read of the returning word misses the winding advance. -/
theorem complete_word_changes (w : ℤ) (address : Fin 3) :
    step (step (step (w, address))) ≠ (w, address) := by
  rw [complete_return]
  intro h
  have advance := congrArg Prod.fst h
  change w + 1 = w at advance
  omega

/-- Any nontrivial cubic phase multiplies a one-step amplitude by a
different phase without changing the phase of its complete turn. -/
theorem full_turn_alias {F : Type*} [Field F] (α β z ω : F)
    (hα : α ≠ 0) (hz : z ≠ 0) (cube : ω ^ 3 = 1) (hω : ω ≠ 1) :
    β * (z * ω) ^ 3 = β * z ^ 3 ∧ α * (z * ω) ≠ α * z := by
  constructor
  · rw [mul_pow, cube, mul_one]
  · intro h
    apply hω
    have eq : (α * z) * ω = (α * z) * 1 := by simpa [mul_assoc] using h
    exact mul_left_cancel₀ (mul_ne_zero hα hz) eq

end OPH.MamenasVisser.DressedTranslation
