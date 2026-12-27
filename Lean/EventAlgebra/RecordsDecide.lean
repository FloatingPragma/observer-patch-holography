import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.List.OfFn
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Records decide every experiment

WHAT IS READ.  The records of an experiment that observers of a set `U` carry out. In each
step one observer of `U` chooses a setting and writes one record. A comparison with another
observer is a record too, a copy of the other's record. The history of an experiment is the
list of its setting-record pairs, newest entry first. Settings form any type, and a setting
may name the observer that acts. Records form a finite type.

WHAT IS ASSUMED.  A description of a world enters only through the odds that it gives to the
next record, given the entries written before it and the chosen setting (`Description`). An
experiment of `n` steps chooses each setting from the entries written before it (`Policy`),
and its outcome is any function of the history after `n` steps. A policy may read the whole
history. A policy of observers who each read only their own records is the special case of a
policy that factors through the records of the acting observer. A setting chosen at random
enters as the record of the device that draws it.

WHAT FOLLOWS.
* `historyLaw`: the odds of each history after `n` steps, defined by recursion as the product
  of the odds of each record given the entries before it. `historyLaw_ne_zero`,
  `sum_historyLaw_written` and `sum_outcomeOdds`: every history with nonzero odds is the one
  that the policy writes with its own records, and the odds of the histories, and of the
  outcomes, sum to one.
* `records_decide_outcomes`: two descriptions that give the same odds for the next record
  give every outcome of every experiment the same odds.
* `records_decide_outcomes_of_reachable`: it suffices that the two descriptions give the same
  odds for the next record on the histories that the experiment reaches with positive odds,
  at the setting that it chooses there.
* `historyLaw_eq_iff_reachable`, `outcomeOdds_id` and `records_decide_iff`: this agreement is
  also necessary for two descriptions to give an experiment the same odds for each of its
  histories, the finest outcome it has.

The theorems compare odds of records. Which description is true lies outside them; they
locate where a difference between two descriptions has to show.

Axiom audit.  The module adds no axiom and uses no native decision procedure. The audit
lines at the end of the file show at most `propext`, `Classical.choice` and `Quot.sound`.
-/

namespace EventAlgebra.RecordsDecide

open Finset

/-- A history of an experiment: its setting-record pairs, newest entry first. -/
abbrev History (A R : Type*) := List (A × R)

/-- A description of a world, read through the records of the observers of a set: the odds
of the next record, given the entries written before it and the chosen setting. The odds are
nonnegative and sum to one over the records. -/
structure Description (A R : Type*) [Fintype R] where
  /-- The odds of the record `r` next, given the history `h` and the setting `a`. -/
  odds : History A R → A → R → ℝ
  /-- Odds are nonnegative. -/
  nonneg : ∀ h a r, 0 ≤ odds h a r
  /-- The odds of the records sum to one. -/
  total : ∀ h a, ∑ r, odds h a r = 1

/-- The rule of an experiment: the setting of the next step, chosen from the entries written
before it. -/
abbrev Policy (A R : Type*) := History A R → A

variable {A R : Type*}

/-- The history that the policy `π` writes with the further records `w`, newest first, after
the history `h`: each setting is the one the policy chooses from the entries before it. -/
def writtenAfter (π : Policy A R) (h : History A R) : List R → History A R
  | [] => h
  | r :: w => (π (writtenAfter π h w), r) :: writtenAfter π h w

/-- The history that the policy `π` writes with the records `w`, newest first. -/
def written (π : Policy A R) (w : List R) : History A R := writtenAfter π [] w

/-- No further record leaves the history as it is. -/
theorem writtenAfter_nil (π : Policy A R) (h : History A R) : writtenAfter π h [] = h := rfl

/-- One further record adds the entry of the setting that the policy chooses. -/
theorem writtenAfter_cons (π : Policy A R) (h : History A R) (r : R) (w : List R) :
    writtenAfter π h (r :: w) = (π (writtenAfter π h w), r) :: writtenAfter π h w := rfl

/-- No record writes the empty history. -/
theorem written_nil (π : Policy A R) : written π [] = [] := rfl

/-- The newest record enters with the setting that the policy chooses from the entries before
it. -/
theorem written_cons (π : Policy A R) (r : R) (w : List R) :
    written π (r :: w) = (π (written π w), r) :: written π w := rfl

/-- The records of the history that the policy writes are the records written. -/
theorem map_snd_written (π : Policy A R) : ∀ w : List R, (written π w).map Prod.snd = w
  | [] => rfl
  | r :: w => by rw [written_cons, List.map_cons, map_snd_written π w]

variable [Fintype R] [DecidableEq A]

/-- The odds that the experiment with policy `π` has written the history `h` after `n` steps:
the product of the odds of each record given the entries before it. A history of another
length, or with a setting other than the one the policy chooses from the entries before it,
has odds zero. -/
noncomputable def historyLaw (D : Description A R) (π : Policy A R) : ℕ → History A R → ℝ
  | 0, [] => 1
  | 0, _ :: _ => 0
  | _ + 1, [] => 0
  | n + 1, (a, r) :: h => historyLaw D π n h * if a = π h then D.odds h a r else 0

/-- Before any step the empty history is certain. -/
@[simp] theorem historyLaw_zero_nil (D : Description A R) (π : Policy A R) :
    historyLaw D π 0 [] = 1 := rfl

/-- Before any step a nonempty history has odds zero. -/
@[simp] theorem historyLaw_zero_cons (D : Description A R) (π : Policy A R) (x : A × R)
    (h : History A R) : historyLaw D π 0 (x :: h) = 0 := rfl

/-- After a step the empty history has odds zero. -/
@[simp] theorem historyLaw_succ_nil (D : Description A R) (π : Policy A R) (n : ℕ) :
    historyLaw D π (n + 1) [] = 0 := rfl

/-- One step multiplies the odds of the history before it by the odds of the new record, at
the setting the policy chooses. -/
theorem historyLaw_succ_cons (D : Description A R) (π : Policy A R) (n : ℕ) (a : A) (r : R)
    (h : History A R) :
    historyLaw D π (n + 1) ((a, r) :: h) =
      historyLaw D π n h * if a = π h then D.odds h a r else 0 := rfl

/-- On the histories that the policy writes, one step multiplies by the odds of the new
record. -/
theorem historyLaw_writtenAfter_cons (D : Description A R) (π : Policy A R) (m : ℕ)
    (h : History A R) (r : R) (w : List R) :
    historyLaw D π (m + 1) (writtenAfter π h (r :: w)) =
      historyLaw D π m (writtenAfter π h w) *
        D.odds (writtenAfter π h w) (π (writtenAfter π h w)) r := by
  rw [writtenAfter_cons, historyLaw_succ_cons, if_pos rfl]

/-- The odds of a history written from the start: the product of the odds of its records. -/
theorem historyLaw_written_cons (D : Description A R) (π : Policy A R) (n : ℕ) (r : R)
    (w : List R) :
    historyLaw D π (n + 1) (written π (r :: w)) =
      historyLaw D π n (written π w) * D.odds (written π w) (π (written π w)) r :=
  historyLaw_writtenAfter_cons D π n [] r w

/-- The odds of a history are nonnegative. -/
theorem historyLaw_nonneg (D : Description A R) (π : Policy A R) :
    ∀ (n : ℕ) (h : History A R), 0 ≤ historyLaw D π n h
  | 0, [] => by rw [historyLaw_zero_nil]; exact zero_le_one
  | 0, x :: h => le_of_eq (historyLaw_zero_cons D π x h).symm
  | n + 1, [] => le_of_eq (historyLaw_succ_nil D π n).symm
  | n + 1, (a, r) :: h => by
    rw [historyLaw_succ_cons]
    refine mul_nonneg (historyLaw_nonneg D π n h) ?_
    split_ifs
    · exact D.nonneg h a r
    · exact le_rfl

/-- Every history with nonzero odds after `n` steps has `n` entries and is the history that
the policy writes with its own records. -/
theorem historyLaw_ne_zero (D : Description A R) (π : Policy A R) :
    ∀ (n : ℕ) (h : History A R), historyLaw D π n h ≠ 0 →
      h.length = n ∧ written π (h.map Prod.snd) = h
  | 0, [] => fun _ => ⟨rfl, rfl⟩
  | 0, x :: h => fun hne => (hne (historyLaw_zero_cons D π x h)).elim
  | n + 1, [] => fun hne => (hne (historyLaw_succ_nil D π n)).elim
  | n + 1, (a, r) :: h => fun hne => by
    rw [historyLaw_succ_cons] at hne
    have ha : a = π h := by
      by_contra ha
      rw [if_neg ha, mul_zero] at hne
      exact hne rfl
    obtain ⟨hlen, hrun⟩ := historyLaw_ne_zero D π n h (left_ne_zero_of_mul hne)
    refine ⟨by rw [List.length_cons, hlen], ?_⟩
    rw [List.map_cons, written_cons, hrun, ha]

/-- A sum over the words of `n + 1` records splits into the newest record and the `n` records
before it. -/
theorem sum_fun_fin_succ {M : Type*} [AddCommMonoid M] (n : ℕ) (F : (Fin (n + 1) → R) → M) :
    ∑ w, F w = ∑ r, ∑ w : Fin n → R, F (Fin.cons r w) := by
  rw [← Fintype.sum_prod_type']
  exact Fintype.sum_equiv (Fin.consEquiv fun _ => R).symm _ _ fun w => by simp

/-- **Marginals.** Summed over the `k` further records, the odds of the histories after
`m + k` steps that extend `h` are the odds of `h` after `m` steps. -/
theorem sum_historyLaw_writtenAfter (D : Description A R) (π : Policy A R) (m : ℕ)
    (h : History A R) :
    ∀ k : ℕ, ∑ w : Fin k → R, historyLaw D π (m + k) (writtenAfter π h (List.ofFn w)) =
      historyLaw D π m h
  | 0 => by simp [writtenAfter_nil]
  | k + 1 => by
    rw [sum_fun_fin_succ]
    simp only [List.ofFn_succ, Fin.cons_zero, Fin.cons_succ, ← Nat.add_assoc,
      historyLaw_writtenAfter_cons]
    rw [Finset.sum_comm]
    simp only [← Finset.mul_sum, D.total, mul_one]
    exact sum_historyLaw_writtenAfter D π m h k

/-- The odds of the histories after `n` steps sum to one over the words of `n` records. -/
theorem sum_historyLaw_written (D : Description A R) (π : Policy A R) :
    ∀ n : ℕ, ∑ w : Fin n → R, historyLaw D π n (written π (List.ofFn w)) = 1
  | 0 => by simp [written_nil]
  | n + 1 => by
    rw [sum_fun_fin_succ]
    simp only [List.ofFn_succ, Fin.cons_zero, Fin.cons_succ, historyLaw_written_cons]
    rw [Finset.sum_comm]
    simp only [← Finset.mul_sum, D.total, mul_one]
    exact sum_historyLaw_written D π n

/-- The odds that the outcome `f` of the experiment of `n` steps reads `o`: the sum of the
odds of the histories, written with the `n` records of a word `w`, whose outcome is `o`. -/
noncomputable def outcomeOdds (D : Description A R) (π : Policy A R) (n : ℕ) {O : Type*}
    [DecidableEq O] (f : History A R → O) (o : O) : ℝ :=
  ∑ w : Fin n → R,
    if f (written π (List.ofFn w)) = o then historyLaw D π n (written π (List.ofFn w)) else 0

/-- The odds of an outcome are nonnegative. -/
theorem outcomeOdds_nonneg (D : Description A R) (π : Policy A R) (n : ℕ) {O : Type*}
    [DecidableEq O] (f : History A R → O) (o : O) : 0 ≤ outcomeOdds D π n f o :=
  Finset.sum_nonneg fun w _ => by
    split_ifs
    · exact historyLaw_nonneg D π n _
    · exact le_rfl

/-- The odds of the outcomes of an experiment sum to one. -/
theorem sum_outcomeOdds (D : Description A R) (π : Policy A R) (n : ℕ) {O : Type*}
    [Fintype O] [DecidableEq O] (f : History A R → O) : ∑ o, outcomeOdds D π n f o = 1 := by
  unfold outcomeOdds
  rw [Finset.sum_comm]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, if_true]
  exact sum_historyLaw_written D π n

/-- Two descriptions that give the same odds for the next record on every history that the
experiment reaches with positive odds in fewer than `n` steps, at the setting it chooses
there, give the same odds to every history after `m ≤ n` steps. -/
theorem historyLaw_congr_of_reachable (D₁ D₂ : Description A R) (π : Policy A R) (n : ℕ)
    (hreach : ∀ m < n, ∀ h, 0 < historyLaw D₁ π m h →
      ∀ r, D₁.odds h (π h) r = D₂.odds h (π h) r) :
    ∀ m ≤ n, historyLaw D₁ π m = historyLaw D₂ π m := by
  intro m
  induction m with
  | zero =>
    intro _
    funext h
    cases h with
    | nil => rw [historyLaw_zero_nil, historyLaw_zero_nil]
    | cons x h => rw [historyLaw_zero_cons, historyLaw_zero_cons]
  | succ m ih =>
    intro hm
    have ih' := ih (Nat.le_of_succ_le hm)
    funext h
    rcases h with _ | ⟨⟨a, r⟩, h⟩
    · rw [historyLaw_succ_nil, historyLaw_succ_nil]
    · rw [historyLaw_succ_cons, historyLaw_succ_cons, ← ih']
      by_cases ha : a = π h
      · subst ha
        rw [if_pos rfl, if_pos rfl]
        rcases (historyLaw_nonneg D₁ π m h).eq_or_lt with h0 | hpos
        · rw [← h0, zero_mul, zero_mul]
        · rw [hreach m hm h hpos r]
      · rw [if_neg ha, if_neg ha]

/-- **Records decide every experiment, reached histories.** Let two descriptions give the same
odds for the next record on every history that an experiment of `n` steps reaches with
positive odds under the first, at the setting that the experiment chooses there. Then every
outcome of that experiment has the same odds under both descriptions. -/
theorem records_decide_outcomes_of_reachable (D₁ D₂ : Description A R) (π : Policy A R)
    (n : ℕ)
    (hreach : ∀ m < n, ∀ h, 0 < historyLaw D₁ π m h →
      ∀ r, D₁.odds h (π h) r = D₂.odds h (π h) r)
    {O : Type*} [DecidableEq O] (f : History A R → O) (o : O) :
    outcomeOdds D₁ π n f o = outcomeOdds D₂ π n f o := by
  unfold outcomeOdds
  rw [historyLaw_congr_of_reachable D₁ D₂ π n hreach n le_rfl]

/-- **Records decide every experiment.** Two descriptions that give the same odds for the next
record, given any history and any setting, give each outcome of every experiment of finitely
many steps the same odds. -/
theorem records_decide_outcomes (D₁ D₂ : Description A R)
    (hodds : ∀ h a r, D₁.odds h a r = D₂.odds h a r) (π : Policy A R) (n : ℕ)
    {O : Type*} [DecidableEq O] (f : History A R → O) (o : O) :
    outcomeOdds D₁ π n f o = outcomeOdds D₂ π n f o :=
  records_decide_outcomes_of_reachable D₁ D₂ π n (fun _ _ h _ r => hodds h (π h) r) f o

/-- Two descriptions that give an experiment the same odds for its histories after `n` steps
give it the same odds for its histories after every smaller number of steps. -/
theorem historyLaw_eq_of_le (D₁ D₂ : Description A R) (π : Policy A R) {m n : ℕ}
    (hmn : m ≤ n) (hlaw : historyLaw D₁ π n = historyLaw D₂ π n) :
    historyLaw D₁ π m = historyLaw D₂ π m := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hmn
  funext h
  rw [← sum_historyLaw_writtenAfter D₁ π m h k, ← sum_historyLaw_writtenAfter D₂ π m h k, hlaw]

/-- Two descriptions that give an experiment the same odds for its histories after `n` steps
give the same odds for the next record on every history that it reaches with positive odds
in fewer than `n` steps, at the setting that it chooses there. -/
theorem reachable_agree_of_historyLaw_eq (D₁ D₂ : Description A R) (π : Policy A R)
    (n : ℕ) (hlaw : historyLaw D₁ π n = historyLaw D₂ π n) :
    ∀ m < n, ∀ h, 0 < historyLaw D₁ π m h → ∀ r, D₁.odds h (π h) r = D₂.odds h (π h) r := by
  intro m hm h hpos r
  have hm0 := historyLaw_eq_of_le D₁ D₂ π hm.le hlaw
  have hm1 := historyLaw_eq_of_le D₁ D₂ π (show m + 1 ≤ n from hm) hlaw
  have e := congrFun hm1 ((π h, r) :: h)
  rw [historyLaw_succ_cons, historyLaw_succ_cons, if_pos rfl, if_pos rfl,
    ← congrFun hm0 h] at e
  exact mul_left_cancel₀ hpos.ne' e

/-- **Records decide every experiment, sharply.** Two descriptions give an experiment of `n`
steps the same odds for each of its histories exactly when they give the same odds for the
next record on every history that the experiment reaches with positive odds in fewer than
`n` steps, at the setting that it chooses there. -/
theorem historyLaw_eq_iff_reachable (D₁ D₂ : Description A R) (π : Policy A R) (n : ℕ) :
    historyLaw D₁ π n = historyLaw D₂ π n ↔
      ∀ m < n, ∀ h, 0 < historyLaw D₁ π m h → ∀ r, D₁.odds h (π h) r = D₂.odds h (π h) r :=
  ⟨reachable_agree_of_historyLaw_eq D₁ D₂ π n,
    fun hreach => historyLaw_congr_of_reachable D₁ D₂ π n hreach n le_rfl⟩

/-- The finest outcome of an experiment is its whole history, and its odds are the odds of the
history. -/
theorem outcomeOdds_id [DecidableEq R] (D : Description A R) (π : Policy A R) (n : ℕ)
    (h : History A R) : outcomeOdds D π n id h = historyLaw D π n h := by
  unfold outcomeOdds
  by_cases h0 : historyLaw D π n h = 0
  · rw [h0]
    refine Finset.sum_eq_zero fun w _ => ?_
    split_ifs with hw
    · rw [id] at hw
      rw [hw, h0]
    · rfl
  · obtain ⟨hlen, hrun⟩ := historyLaw_ne_zero D π n h h0
    subst hlen
    have hw₀ : List.ofFn (Prod.snd ∘ h.get) = h.map Prod.snd := by
      rw [← List.map_ofFn, List.ofFn_get]
    rw [Finset.sum_eq_single (Prod.snd ∘ h.get)]
    · rw [hw₀, hrun, if_pos (show id h = h from rfl)]
    · intro w _ hne
      rw [if_neg]
      intro hw
      apply hne
      apply List.ofFn_injective
      rw [hw₀, ← map_snd_written π (List.ofFn w), show written π (List.ofFn w) = h from hw]
    · intro habs
      exact absurd (Finset.mem_univ _) habs

/-- **Records decide every experiment, both ways.** Two descriptions give the same odds to each
history of an experiment of `n` steps, its finest outcome, exactly when they give the same
odds for the next record on every history that the experiment reaches with positive odds in
fewer than `n` steps, at the setting that it chooses there. -/
theorem records_decide_iff [DecidableEq R] (D₁ D₂ : Description A R) (π : Policy A R)
    (n : ℕ) :
    (∀ h : History A R, outcomeOdds D₁ π n id h = outcomeOdds D₂ π n id h) ↔
      ∀ m < n, ∀ h, 0 < historyLaw D₁ π m h → ∀ r, D₁.odds h (π h) r = D₂.odds h (π h) r := by
  rw [← historyLaw_eq_iff_reachable]
  constructor
  · intro hall
    funext h
    rw [← outcomeOdds_id, ← outcomeOdds_id, hall h]
  · intro hlaw h
    rw [outcomeOdds_id, outcomeOdds_id, hlaw]

assert_no_sorry map_snd_written
assert_no_sorry historyLaw_nonneg
assert_no_sorry historyLaw_ne_zero
assert_no_sorry sum_historyLaw_writtenAfter
assert_no_sorry sum_historyLaw_written
assert_no_sorry outcomeOdds_nonneg
assert_no_sorry sum_outcomeOdds
assert_no_sorry historyLaw_congr_of_reachable
assert_no_sorry records_decide_outcomes_of_reachable
assert_no_sorry records_decide_outcomes
assert_no_sorry historyLaw_eq_of_le
assert_no_sorry reachable_agree_of_historyLaw_eq
assert_no_sorry historyLaw_eq_iff_reachable
assert_no_sorry outcomeOdds_id
assert_no_sorry records_decide_iff

#print axioms historyLaw_ne_zero
#print axioms sum_historyLaw_written
#print axioms sum_outcomeOdds
#print axioms records_decide_outcomes_of_reachable
#print axioms records_decide_outcomes
#print axioms historyLaw_eq_iff_reachable
#print axioms outcomeOdds_id
#print axioms records_decide_iff

end EventAlgebra.RecordsDecide
