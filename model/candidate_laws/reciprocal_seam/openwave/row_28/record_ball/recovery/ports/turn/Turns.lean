import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The spherical parallel transport formula and disjoint interiors are
geometric hypotheses. Angles are measured in turns. -/
namespace ReciprocalSeam.Turns
set_option autoImplicit false

theorem one {area : ℝ} {k : ℤ} (pos : 0 < area)
    (wrapped : 2*area = (k : ℝ)) : 1 ≤ 2*area := by
  have h : (0 : ℝ) < k := by linarith
  have hk : (0 : ℤ) < k := by exact_mod_cast h
  rw [wrapped]
  have : (1 : ℤ) ≤ k := hk
  exact_mod_cast this

theorem three {a b c : ℝ} {i j : ℤ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (cover : a+b+c ≤ 1)
    (h : 2*a = (i : ℝ)) (g : 2*b = (j : ℝ)) :
    False := by linarith [one ha h, one hb g]

theorem small {a b c ε : ℝ}
    (cover : a+b+c ≤ 1) (precision : 3*ε < 1)
    (h : 2*a ≤ ε ∨ 1-ε ≤ 2*a)
    (g : 2*b ≤ ε ∨ 1-ε ≤ 2*b)
    (f : 2*c ≤ ε ∨ 1-ε ≤ 2*c) :
    2*a ≤ ε ∨ 2*b ≤ ε ∨ 2*c ≤ ε := by
  rcases h with ha|ha
  · exact Or.inl ha
  rcases g with hb|hb
  · exact Or.inr (Or.inl hb)
  rcases f with hc|hc
  · exact Or.inr (Or.inr hc)
  linarith

assert_no_sorry one
assert_no_sorry three
assert_no_sorry small
end ReciprocalSeam.Turns
