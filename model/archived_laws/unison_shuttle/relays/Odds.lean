import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Compare the two assignments of an unordered pair of guiding readings.
The hypotheses in ODDS_PLAN.md supply independent variance-three Gaussian
errors and a fresh fair opportunity to move on an admitted first contact.
The argument below compares the resulting density weights. It does not
derive the instrument model, the selected records or a confidence limit. -/

namespace Shuttle.Relays.Odds

open Finset

/-- The common normalization cancels in the two assignments. -/
noncomputable def exponent (A B a b : ℝ) : ℝ := -((A - a)^2 + (B - b)^2) / 6

theorem swapExponent (A B a b : ℝ) :
    exponent A B a b - exponent B A a b = (A - B) * (a - b) / 3 := by
  unfold exponent
  ring

/-- The winning reading must strictly beat its partner, the third
competitor and the common threshold. The comparison omits exact ties. -/
def first (A B third threshold : ℝ) : Prop :=
  B < A ∧ third < A ∧ threshold < A

/-- For exchangeable errors the swap pairs every strict win by the
lower-mean spoke with a strict win by the higher-mean one. The third
competitor and the common threshold stay fixed. -/
theorem swapCompetitor {a b e f third threshold : ℝ} (ordered : b ≤ a)
    (win : first (b + f) (a + e) third threshold) :
    first (a + f) (b + e) third threshold := by
  obtain ⟨h₁, h₂, h₃⟩ := win
  exact ⟨by linarith, by linarith, by linarith⟩

/-- Both assignments have the same maximum. In either assignment, the
larger value must pass the same gate before the fair split can move. -/
noncomputable def moveWeight (A B a b third threshold : ℝ) : ℝ :=
  if max A B > third ∧ max A B > threshold then Real.exp (exponent A B a b) / 2
  else 0

variable {A B third threshold : ℝ}

/-- Given the unordered pair and the third competitor, the fresh
one-half factor drops out of the odds of the two first moves. -/
theorem firstMoveOdds (gate : first A B third threshold) (a b : ℝ) :
    moveWeight A B a b third threshold / moveWeight B A a b third threshold =
      Real.exp ((A - B) * (a - b) / 3) := by
  obtain ⟨ab, ht, hp⟩ := gate
  rw [← swapExponent, Real.exp_sub]
  simp only [moveWeight, max_eq_left ab.le, max_eq_right ab.le, gt_iff_lt,
    ht, hp, and_self, if_true]
  exact div_div_div_cancel_right₀ (by norm_num : (2 : ℝ) ≠ 0) _ _

/-- Orient the pair in the direction being scored. A higher signed
mean contrast strictly increases its odds even for differing centres. -/
theorem tilt (gate : first A B third threshold) {a b c d : ℝ}
    (stronger : c - d < a - b) :
    moveWeight A B c d third threshold / moveWeight B A c d third threshold <
    moveWeight A B a b third threshold / moveWeight B A a b third threshold := by
  rw [firstMoveOdds gate, firstMoveOdds gate, Real.exp_lt_exp]
  exact div_lt_div_of_pos_right
    (mul_lt_mul_of_pos_left stronger (sub_pos.mpr gate.1)) (by norm_num)

/-- An interval establishing positivity of the *true* signed sum
certifies at least one increased directional contrast and odds.
No independence among hits is needed for this last implication. -/
theorem someHit {ι : Type*} {hits : Finset ι} {m d h g : ι → ℝ}
    (ordered : ∀ i ∈ hits, 0 < d i)
    (positive : 0 < ∑ i ∈ hits, m i * d i * (h i - g i) / 3) :
    ∃ i ∈ hits, 0 < m i * (h i - g i) ∧
      Real.exp (m i * d i * g i / 3) < Real.exp (m i * d i * h i / 3) := by
  by_contra none
  apply (not_le.mpr positive)
  refine sum_nonpos fun i hi => ?_
  by_contra! pos
  apply none
  have split : m i * d i * (h i - g i) / 3 = d i * (m i * (h i - g i)) / 3 := by ring
  have contrast : 0 < m i * (h i - g i) := by
    by_contra! weak
    have hn := mul_nonpos_of_nonneg_of_nonpos (ordered i hi).le weak
    linarith
  refine ⟨i, hi, contrast, Real.exp_lt_exp.mpr ?_⟩
  linarith

assert_no_sorry swapExponent
assert_no_sorry swapCompetitor
assert_no_sorry firstMoveOdds
assert_no_sorry tilt
assert_no_sorry someHit
#print axioms swapExponent
#print axioms swapCompetitor
#print axioms firstMoveOdds
#print axioms tilt
#print axioms someHit

end Shuttle.Relays.Odds
