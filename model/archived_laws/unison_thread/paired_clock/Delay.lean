import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional on stationary elapsed time per write, the same path both
ways in both settings, and a nonnegative residual independent of w.
No assumption that the material path saturates a null budget. -/

namespace Thread.PairedClock

/-- b converts one M write into A units. A does not know how much of the
two-leg excess is processing. Only three scheduled combinations are needed. -/
def Fits (a b R h₁ h₂ : ℝ) : Prop :=
  0 ≤ R ∧ 0 ≤ h₁ ∧ 0 ≤ h₂ ∧
  3*a = b + 2*R + h₁ ∧ 5*a = 3*b + 2*R + h₁ ∧ 5*a = b + 2*R + h₂

theorem slopes {a b R h₁ h₂ : ℝ} (h : Fits a b R h₁ h₂) :
    b = a ∧ h₂ = h₁ + 2*a ∧ 0 ≤ R ∧ R ≤ a := by
  rcases h with ⟨hr, hp, _, u, v, w⟩
  exact ⟨by linarith, by linarith, hr, by linarith⟩

theorem sharp (a b R : ℝ) :
    (∃ h₁ h₂, Fits a b R h₁ h₂) ↔ b = a ∧ 0 ≤ R ∧ R ≤ a := by
  constructor
  · rintro ⟨h₁, h₂, h⟩
    obtain ⟨e, _, hr, hu⟩ := slopes h
    exact ⟨e, hr, hu⟩
  · rintro ⟨rfl, hr, hu⟩
    exact ⟨2*b-2*R, 4*b-2*R, hr, by linarith, by linarith,
      by ring, by ring, by ring⟩

/-- All settings, including the withheld waits. -/
theorem extend (a R w L : ℝ) :
    a * (w + 2*L) = w*a + 2*R + (2*L*a - 2*R) := by ring

/-- A bound on the shortest setting's non-flight part narrows the interval. -/
theorem calibration {a b R h₁ h₂ slack : ℝ} (h : Fits a b R h₁ h₂)
    (hs : h₁ ≤ slack) : a - slack/2 ≤ R := by
  have e := (slopes h).1
  rcases h with ⟨_, _, _, u, _, _⟩
  linarith

/-- If each complete comparison misses by ≤ ε, an apparent slope can
move by ε and the excess contrast by twice that. -/
theorem robust {a b R h₁ h₂ ε : ℝ}
    (x : -ε ≤ 3*a - (b + 2*R + h₁)) (X : 3*a - (b + 2*R + h₁) ≤ ε)
    (y : -ε ≤ 5*a - (3*b + 2*R + h₁)) (Y : 5*a - (3*b + 2*R + h₁) ≤ ε)
    (z : -ε ≤ 5*a - (b + 2*R + h₂)) (Z : 5*a - (b + 2*R + h₂) ≤ ε) :
    a - ε ≤ b ∧ b ≤ a + ε ∧
    2*a - 2*ε ≤ h₂ - h₁ ∧ h₂ - h₁ ≤ 2*a + 2*ε := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

assert_no_sorry slopes
assert_no_sorry sharp
assert_no_sorry extend
assert_no_sorry calibration
assert_no_sorry robust
#print axioms sharp
#print axioms extend
#print axioms calibration
#print axioms robust

end Thread.PairedClock
