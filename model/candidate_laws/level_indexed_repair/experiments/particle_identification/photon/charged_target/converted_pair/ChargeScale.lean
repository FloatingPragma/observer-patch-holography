import Mathlib.Data.Int.Basic
import Mathlib.Tactic

/-! A conditional single-product test for the measured factor of two.
Charge is in thirds of the electron unit. The one-cell exterior code has
three colour occupations, one charged weak occupation and one neutral mode.
No assertion identifies a counted repair or an optical deposit with a mode. -/

namespace JoinedChargeScale

def OneCell (n : ℤ) : Prop :=
  ∃ k l : ℤ, 0 ≤ k ∧ k ≤ 3 ∧ (l = 0 ∨ l = 1) ∧ n = k - 3*l

theorem oneCell_iff (n : ℤ) : OneCell n ↔ -3 ≤ n ∧ n ≤ 3 := by
  constructor
  · rintro ⟨k, l, hk0, hk3, hl, hn⟩
    omega
  · intro hn
    by_cases h : n < 0
    · exact ⟨n + 3, 1, by omega, by omega, Or.inr rfl, by omega⟩
    · exact ⟨n, 0, by omega, by omega, Or.inl rfl, by omega⟩

/-- a is integer because the first product has charge in thirds.
If the other is one cell and has twice its magnitude, the first is one third. -/
theorem factor_two {a : ℤ} (ha : 0 < a) (hm : OneCell (-2*a)) : a = 1 := by
  obtain ⟨lo, hi⟩ := (oneCell_iff _).mp hm
  omega

/-- A common multiplicative scale cancels. An open interval for the
magnitude ratio excluding both 3/2 and 3 suffices. -/
theorem ratio_window {d m : ℤ} (hd : 1 ≤ d ∧ d ≤ 3) (hm : 1 ≤ m ∧ m ≤ 3)
    (lower : 3*d < 2*m) (upper : m < 3*d) : d = 1 ∧ m = 2 := by
  omega

theorem negative_residues (k l : ℤ) :
    (k - 3*l = -1 → k % 3 = 2) ∧ (k - 3*l = -2 → k % 3 = 1) := by
  omega

theorem unit_and_double : OneCell (-3) ∧ ¬ OneCell (-6) := by
  simp [oneCell_iff]

end JoinedChargeScale
