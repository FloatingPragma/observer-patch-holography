import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar step only. The two-partner experiment and stationarity argument
supply the three match equations. Area, stress and absolute units are separate. -/

namespace ReciprocalSeam.ShortEcho

/-- Work with changes of three match frequencies, in order AB at 288,
BA at 290 and AB at 290. No entropy or geometry is needed for the inverse. -/
theorem contacts {o m i a b c : ℝ}
    (ha : 4*a = o) (hb : 8*b = o+m) (hc : 8*c = o+i) :
    o = 4*a ∧ m = 8*b - 4*a ∧ i = 8*c - 4*a ∧
    10*o + 4*m + 2*i = 16*a + 32*b + 16*c ∧
    2*o + 2*m + i = -4*a + 16*b + 8*c := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- The declared regional instrument. Equality of shell means and fixed
longitudinal pressure reduce to two independent null measurements. -/
theorem equal_shells {o m i a b d₁ d₂ d₃ : ℝ}
    (ha : 4*a = o) (hb : 8*b = o+m)
    (h₁ : d₁ = 9*o + 9*m + 9*i)
    (h₂ : d₂ = 87*o + 66*m + 45*i)
    (h₃ : d₃ = 333*o + 186*m + 105*i) :
    (o = 0 ∧ 2*(d₂-d₁)/3 = 2*(d₃-d₂)/5) ↔ (a = 0 ∧ b = 0) := by
  constructor
  · rintro ⟨hp, hs⟩
    constructor <;> linarith
  · rintro ⟨hx, hy⟩
    constructor <;> linarith

theorem amplitude {o m i a b c : ℝ}
    (ha : 4*a = o) (hb : 8*b = o+m) (hc : 8*c = o+i)
    (hx : a = 0) (hy : b = 0) :
    52*o + 38*m + 24*i = 192*c := by
  linarith

assert_no_sorry contacts
assert_no_sorry equal_shells
assert_no_sorry amplitude

end ReciprocalSeam.ShortEcho
