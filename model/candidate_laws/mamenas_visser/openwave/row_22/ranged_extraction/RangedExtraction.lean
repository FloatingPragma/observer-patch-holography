import Mathlib.Tactic

namespace OPH.MamenasVisser.RangedExtraction

/-- Three retained offers per leg give seven eighths admission on a
single leg. Both legs are needed before reading the returning pair. -/
theorem completed_return :
    (1 - (1 / 2 : ℚ) ^ 3) ^ 2 = 49 / 64 := by norm_num

/-- Recovering the selective battery record on a completed return does
not require restoring its frequency per launched herald. -/
theorem amplified_yield (nearCoherent nearCopied farCoherent farCopied : ℚ)
    (h₁ : nearCoherent = farCoherent) (h₂ : nearCopied = farCopied) :
    (49 / 64 : ℚ) * farCoherent - 49 / 64 * farCopied =
      49 / 64 * (nearCoherent - nearCopied) := by
  rw [← h₁, ← h₂]
  ring

/-- The final exchange gives one quarter transfer probability on a
joint-minus cohort. Its one additional negative contributes one
quarter of that cohort to the sign register. -/
theorem native_payout (matter switch : ℚ) :
    (3 / 8 * (matter / 4 - switch / 4) - 7 / 8 * switch) -
      (1 / 4 * (matter / 4 - switch / 4) - 3 / 4 * switch) =
      (matter - 5 * switch) / 32 := by ring

/-- Any two equal initial clock ledgers preserved by the native
comparison give zero difference in total residual-plus-store work. -/
theorem complete_clock_balance (donorA coldA weightA donorB coldB weightB initial : ℚ)
    (a : donorA + coldA + weightA = initial)
    (b : donorB + coldB + weightB = initial) :
    (donorA + coldA + weightA) - (donorB + coldB + weightB) = 0 := by
  rw [a, b, sub_self]

end OPH.MamenasVisser.RangedExtraction
