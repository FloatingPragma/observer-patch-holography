import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

/-!
# Retaining the actual signed pair under order and reachability tests

At one close assume a double, a vacancy and singles everywhere else.
Use the NEXT appointments. This file assumes their measured inversions
obey the priority rule, and the allowed transition relation contains
the actual adjacent moves. It does not authenticate a file, prove either
instrument hypothesis or turn contact order into physical time.
-/

namespace SeatFlux

noncomputable section

open scoped Classical

variable {α : Type*}

/-- The signs are ordered. Each pair already excludes coincident positions. -/
structure Pair (α : Type*) where
  pos : α
  neg : α
  distinct : pos ≠ neg

def Pair.atCharge (p : Pair α) (i : α) : ℝ :=
  if i = p.pos then 1 else if i = p.neg then -1 else 0

def Pair.hits (p : Pair α) (i : α) : Prop := i = p.pos ∨ i = p.neg

def score (p : Pair α) (i j : α) (c : ℝ) : ℝ :=
  let d := p.atCharge i - p.atCharge j
  d * c - |d| / 2

/-- Smaller ranks come first on the ballot. Higher scores are served
first and equal scores retain ballot order. Use closings oriented at i. -/
def Inverted (p : Pair α) (i j k : α) (rj rk : ℕ) (cj ck : ℝ) : Prop :=
  rj < rk ∧
    (score p i j cj < score p i k ck ∨
      (score p i k ck = score p i j cj ∧ rk < rj))

theorem zero_of_miss {p : Pair α} {i : α} (h : ¬p.hits i) : p.atCharge i = 0 := by
  have hp : i ≠ p.pos := fun e => h (Or.inl e)
  have hn : i ≠ p.neg := fun e => h (Or.inr e)
  simp [Pair.atCharge, hp, hn]

/-- No input from the amplitudes of either closing is needed. -/
theorem inversion_hits {p : Pair α} {i j k : α} {rj rk : ℕ} {cj ck : ℝ}
    (inv : Inverted p i j k rj rk cj ck) :
    p.hits i ∨ p.hits j ∨ p.hits k := by
  by_cases hi : p.hits i
  · exact Or.inl hi
  by_cases hj : p.hits j
  · exact Or.inr (Or.inl hj)
  by_cases hk : p.hits k
  · exact Or.inr (Or.inr hk)
  rcases inv with ⟨earlier, better | tie⟩
  · simp [score, zero_of_miss hi, zero_of_miss hj, zero_of_miss hk] at better
  · exact (Nat.lt_asymm earlier tie.2).elim

/-- A necessary condition only. Discarding scores and keeping triples
can retain extra pairs, including both sign assignments. -/
def Cover (observed : α → α → α → Prop) (p : Pair α) : Prop :=
  ∀ i j k, observed i j k → p.hits i ∨ p.hits j ∨ p.hits k

theorem covered {observed : α → α → α → Prop} {p : Pair α}
    (auth : ∀ i j k, observed i j k →
      ∃ rj rk cj ck, Inverted p i j k rj rk cj ck) : Cover observed p := by
  intro i j k h
  obtain ⟨_, _, _, _, inv⟩ := auth i j k h
  exact inversion_hits inv

section Filter

variable {β : Type*} (keep : ℕ → β → Prop) (step : ℕ → β → β → Prop)

/-- Retain candidates reachable from the preceding forward set. -/
def forward : ℕ → β → Prop
  | 0, x => keep 0 x
  | i+1, y => keep (i+1) y ∧ ∃ x, forward i x ∧ step i x y

/-- At index i with n further transitions, require a successor in the
backward-filtered set. The last layer starts at the forward survivors. -/
def survivors : ℕ → ℕ → β → Prop
  | 0, i, x => forward keep step i x
  | n+1, i, x => forward keep step i x ∧
      ∃ y, step i x y ∧ survivors n (i+1) y

variable {keep step} {path : ℕ → β} {endIndex : ℕ}

theorem forward_keeps
    (ok : ∀ i, i ≤ endIndex → keep i (path i))
    (moves : ∀ i, i < endIndex → step i (path i) (path (i+1)))
    {i : ℕ} (hi : i ≤ endIndex) : forward keep step i (path i) := by
  induction i with
  | zero => exact ok 0 hi
  | succ i ih =>
    exact ⟨ok _ hi, path i, ih (Nat.le_of_succ_le hi), moves i hi⟩

/-- Filtering through the final indexed close i+n keeps every path
that satisfies all supplied unary and adjacent constraints. -/
theorem no_loss {i n : ℕ}
    (ok : ∀ t, t ≤ i+n → keep t (path t))
    (moves : ∀ t, t < i+n → step t (path t) (path (t+1))) :
    survivors keep step n i (path i) := by
  induction n generalizing i with
  | zero => exact forward_keeps ok moves (Nat.le_refl _)
  | succ n ih =>
    have lt : i < i+n.succ := Nat.succ_le_succ (Nat.le_add_right i n)
    have next : i+1+n = i+n.succ := Nat.add_right_comm i 1 n
    refine ⟨forward_keeps ok moves lt.le, path (i+1), moves i lt, ih ?_ ?_⟩
    · rw [next]
      exact ok
    · rw [next]
      exact moves

theorem singleton {i n : ℕ} {answer : β}
    (ok : ∀ t, t ≤ i+n → keep t (path t))
    (moves : ∀ t, t < i+n → step t (path t) (path (t+1)))
    (only : ∀ x, survivors keep step n i x → x = answer) :
    path i = answer :=
  only _ (no_loss ok moves)

end Filter

/-- Apply the two finite implications to an authenticated list of triples
at each close. No unobserved pair is presumed to have met or failed to meet. -/
theorem recover {i n : ℕ} {observed : ℕ → α → α → α → Prop}
    {path : ℕ → Pair α} {step : ℕ → Pair α → Pair α → Prop}
    {answer : Pair α}
    (auth : ∀ t, t ≤ i+n → ∀ a b c, observed t a b c →
      ∃ rj rk cj ck, Inverted (path t) a b c rj rk cj ck)
    (moves : ∀ t, t < i+n → step t (path t) (path (t+1)))
    (only : ∀ p, survivors (fun t => Cover (observed t)) step n i p → p = answer) :
    path i = answer :=
  singleton (fun t ht => covered (auth t ht)) moves only

assert_no_sorry inversion_hits
assert_no_sorry covered
assert_no_sorry forward_keeps
assert_no_sorry no_loss
assert_no_sorry singleton
assert_no_sorry recover

/-- A local reading can sharpen the candidate predicate, provided that
reading is sound on the actual path. -/
theorem recover_with_local {i n : ℕ} {observed : ℕ → α → α → α → Prop}
    {path : ℕ → Pair α} {step : ℕ → Pair α → Pair α → Prop}
    {localOK : ℕ → Pair α → Prop} {answer : Pair α}
    (auth : ∀ t, t ≤ i+n → ∀ a b c, observed t a b c →
      ∃ rj rk cj ck, Inverted (path t) a b c rj rk cj ck)
    (reading : ∀ t, t ≤ i+n → localOK t (path t))
    (moves : ∀ t, t < i+n → step t (path t) (path (t+1)))
    (only : ∀ p, survivors (fun t q => Cover (observed t) q ∧ localOK t q)
      step n i p → p = answer) : path i = answer :=
  singleton (keep := fun t q => Cover (observed t) q ∧ localOK t q)
    (fun t ht => ⟨covered (auth t ht), reading t ht⟩) moves only

def Pair.flip (p : Pair α) : Pair α := ⟨p.neg, p.pos, Ne.symm p.distinct⟩

theorem Cover.flip {observed : α → α → α → Prop} {p : Pair α}
    (h : Cover observed p) : Cover observed p.flip := by
  have rev : ∀ i, p.hits i → p.flip.hits i := fun _ hi => Or.elim hi Or.inr Or.inl
  intro i j k inv
  exact Or.imp (rev i) (Or.imp (rev j) (rev k)) (h i j k inv)

/-- When the transition test treats the signs alike, inversion coverage
and reachability alone cannot orient a surviving actual trajectory. -/
theorem orientation_ambiguous {i n : ℕ} {observed : ℕ → α → α → α → Prop}
    {path : ℕ → Pair α} {step : ℕ → Pair α → Pair α → Prop}
    (ok : ∀ t, t ≤ i+n → Cover (observed t) (path t))
    (moves : ∀ t, t < i+n → step t (path t) (path (t+1)))
    (symmetric : ∀ t p q, step t p q → step t p.flip q.flip) :
    survivors (fun t => Cover (observed t)) step n i (path i) ∧
    survivors (fun t => Cover (observed t)) step n i (path i).flip ∧
    (path i).pos ≠ (path i).flip.pos := by
  refine ⟨no_loss ok moves, ?_, (path i).distinct⟩
  exact no_loss (path := fun t => (path t).flip) (fun t ht => (ok t ht).flip)
    (fun t ht => symmetric t _ _ (moves t ht))

assert_no_sorry recover_with_local
assert_no_sorry orientation_ambiguous

end

end SeatFlux
