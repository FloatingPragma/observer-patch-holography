import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
# Multiplicative spread required by two nested pairs of credit intervals

The signed-order reader on sweep 7/1 gives the following strict precedence:
35#1 < 18#2, 18#4 < 35#2, and 35#4 < 18#5. The middle comparison is
shared by the two nestings. A and B are dates proposed by the two observers
in comparable units. Local origins and lower periods can be different.
Only differences on a single observer's book are timed. Cross-book
inequalities express the measured causal order under the proposed comparison.
-/

namespace OPH.LevelIndexedRepair.NestedCreditPeriods

/-- Four consecutive credit dates of one observer. -/
structure FourCredits where
  first : ℝ
  second : ℝ
  third : ℝ
  fourth : ℝ

/-- The clock's consecutive credit periods lie in [p, K p]. -/
def InBand (c : FourCredits) (p K : ℝ) : Prop :=
  (p ≤ c.second - c.first ∧ c.second - c.first ≤ K * p) ∧
  (p ≤ c.third - c.second ∧ c.third - c.second ≤ K * p) ∧
  (p ≤ c.fourth - c.third ∧ c.fourth - c.third ≤ K * p)

/-- A represents 35#1..4 and B represents 18#2..5. No other comparisons
from the native books are needed for the lower bound. -/
def RecordedOrder (A B : FourCredits) : Prop :=
  A.first < B.first ∧ B.third < A.second ∧ A.fourth < B.fourth

/-- Strict containment of two successive inner intervals bounds the
duration of their containing interval on the other observer's book. -/
theorem two_inside {start a b c finish p cap : ℝ}
    (enter : start < a) (first : p ≤ b - a) (second : p ≤ c - b)
    (leave : c < finish) (outer : finish - start ≤ cap) : 2 * p < cap := by
  linarith

theorem period_inequalities {A B : FourCredits} {p q K : ℝ}
    (record : RecordedOrder A B) (at35 : InBand A p K) (at18 : InBand B q K) :
    2 * p < K * q ∧ 2 * q < K * p := by
  obtain ⟨enter, cross, leave⟩ := record
  exact ⟨two_inside cross at35.2.1.1 at35.2.2.1 leave at18.2.2.2,
         two_inside enter at18.1.1 at18.2.1.1 cross at35.1.2⟩

/-- Neither a relative period change nor a shift of clock origins can
give spread at most two if both books respect these three signed links. -/
theorem spread_gt_two {A B : FourCredits} {p q K : ℝ}
    (hp : 0 < p) (hq : 0 < q) (record : RecordedOrder A B)
    (at35 : InBand A p K) (at18 : InBand B q K) : 2 < K := by
  obtain ⟨hpq, hqp⟩ := period_inequalities record at35 at18
  by_contra! h
  have upper := mul_le_mul_of_nonneg_right h (add_pos hp hq).le
  linarith

/-- For the recorded nesting constraints considered alone, K>2 is also
sufficient with equal lower periods. A full book can have additional links. -/
theorem sharp_for_nesting {K : ℝ} (hK : 2 < K) :
    ∃ A B : FourCredits, RecordedOrder A B ∧ InBand A 1 K ∧ InBand B 1 K := by
  let ε := (K - 2) / 2
  refine ⟨⟨0, K, K + 1, K + 2⟩, ⟨ε, ε + 1, ε + 2, ε + 2 + K⟩, ?_⟩
  dsimp [RecordedOrder, InBand, ε]
  repeat' apply And.intro
  all_goals linarith

/-- On the reference exposure h₁ contains the g₁ gap and a certified travel
or waiting margin T. On challenge, h₂ is the interval between receipts of
the two matched sends, Δs is their sending interval and g₂ contains it.
The two one-sided calibration errors permit the corresponding local gaps
to change between exposures. All durations are in the proposed common units. -/
theorem delay_change_bound {h₁ g₁ h₂ g₂ T Δs D₁ D₂ e_h e_g : ℝ}
    (reference : g₁ + T ≤ h₁) (arrival : h₂ = Δs + (D₂ - D₁))
    (sends : Δs ≤ g₂) (receiverError : h₁ - h₂ ≤ e_h)
    (senderError : g₂ - g₁ ≤ e_g) :
    T - e_h - e_g ≤ D₂ - D₁ := by
  linarith

/-- A positive interior wait in either containment makes the bound strict. -/
theorem delay_change_strict {h₁ g₁ h₂ g₂ T Δs D₁ D₂ e_h e_g : ℝ}
    (reference : g₁ + T ≤ h₁) (arrival : h₂ = Δs + (D₂ - D₁))
    (sends : Δs ≤ g₂) (interior : g₁ + T < h₁ ∨ Δs < g₂)
    (receiverError : h₁ - h₂ ≤ e_h) (senderError : g₂ - g₁ ≤ e_g) :
    T - e_h - e_g < D₂ - D₁ := by
  rcases interior with h | h <;> linarith

end OPH.LevelIndexedRepair.NestedCreditPeriods
