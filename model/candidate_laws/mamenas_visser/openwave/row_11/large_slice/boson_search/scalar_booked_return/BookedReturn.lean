import Mathlib.Data.Nat.Basic
import Mathlib.Data.Int.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.BookedReturn

/-- The four field readings are for the direct edge and three detour edges.
    The two branches carry the same endpoint boundary. -/
def boundary (direct a b c : ℤ) : ℤ × ℤ × ℤ × ℤ :=
  (-direct-a, a-b, b-c, direct+c)

theorem path_boundary (step : ℤ) :
    boundary step 0 0 0 = boundary 0 step step step := by
  simp [boundary]

theorem correction_closed (step : ℤ) :
    boundary step (-step) (-step) (-step) = (0, 0, 0, 0) := by
  simp [boundary]

/-- Each local compensated hop touches one field coordinate. Changing
    all four coordinates by a signed unit needs at least four hops,
    even with repeated visits and arbitrarily many extra edges. -/
theorem minimum_compensated_hops (direct detour₁ detour₂ detour₃ rest : ℕ)
    (h₀ : 1 ≤ direct) (h₁ : 1 ≤ detour₁) (h₂ : 1 ≤ detour₂) (h₃ : 1 ≤ detour₃) :
    4 ≤ direct + detour₁ + detour₂ + detour₃ + rest := by
  omega

theorem four_readings_must_change (p₀ n₀ p₁ n₁ p₂ n₂ p₃ n₃ rest : ℕ)
    (h₀ : (p₀ : ℤ) - n₀ = 1) (h₁ : (p₁ : ℤ) - n₁ = -1)
    (h₂ : (p₂ : ℤ) - n₂ = -1) (h₃ : (p₃ : ℤ) - n₃ = -1) :
    4 ≤ (p₀+n₀) + (p₁+n₁) + (p₂+n₂) + (p₃+n₃) + rest := by
  apply minimum_compensated_hops <;> omega

end OPH.MamenasVisser.BookedReturn
