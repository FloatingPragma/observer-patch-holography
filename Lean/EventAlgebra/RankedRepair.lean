import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Basic
import Mathlib.Order.Monotone.Basic
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# The edge fixes the inside

WHAT IS READ.  Observers `V` with entries in `α`.  A ranked network (`Ranked`): every observer has
a rank; observers of rank `0` are given, and no repair changes their entries; an observer `v` of
rank at least `1` is computed, with a finite set `reads v` of observers it reads, all of lower rank,
and a rule `rule v` that depends only on the entries of `reads v`.  The repair at a computed
observer replaces its entry by the value of its rule (`attempt`; an attempt at a given observer
changes nothing).  A state is agreed when every computed entry equals its rule.  An order of work is
a sequence `s` of attempted observers; `run x₀ s n` is the state after the first `n` attempts from
`x₀`, and `changes x v T` counts the attempts among the first `T` that change the entry of `v`.

WHAT IS ASSUMED.  Only the ranked network.  For the fair order, finitely many observers.

WHAT IS PROVED (Proposition "The edge fixes the inside").
* (a) `exists_unique_agreed`: for given entries `b` there is exactly one agreed state with these
  given entries; it is `agreedState b`, computed rank by rank.
* (b) `changes_le_bound`: in every order of work a computed observer `v` changes its entry at most
  `bound v` times, where `bound v = 1 + ∑ bound u` over the observers `u` that `v` reads and
  `bound u = 0` for given ones (`bound_computed`, `bound_given`).  `changes_le_reads` is the step:
  `v` changes at most once more than the observers it reads together.
* (b) `fair_ends`: with finitely many observers every fair order of work is constant from some
  attempt on, and its state is the agreed state with the given entries of the start.
* (b) `sweep_eq`: one sweep through the observers in order of rank ends at that agreed state.

An attempt is a unit of work.  No statement uses a time of any observer.
-/

namespace OPH.RankedRepair

open Finset

variable {V α : Type*} [DecidableEq V]

/-- A ranked network: given observers have rank `0`; a computed observer reads finitely many
observers of lower rank, and its rule depends only on their entries. -/
structure Ranked (V α : Type*) where
  /-- The rank of an observer; rank `0` for given observers. -/
  rank : V → ℕ
  /-- The observers that a computed observer reads. -/
  reads : V → Finset V
  /-- The rule of a computed observer. -/
  rule : V → (V → α) → α
  /-- A computed observer reads only observers of lower rank. -/
  reads_lt : ∀ v, 0 < rank v → ∀ u ∈ reads v, rank u < rank v
  /-- The rule of `v` depends only on the entries that `v` reads. -/
  rule_local : ∀ v (x y : V → α), (∀ u ∈ reads v, x u = y u) → rule v x = rule v y

namespace Ranked

variable (S : Ranked V α)

/-- The state is agreed: every computed entry equals its rule. -/
def Agreed (x : V → α) : Prop := ∀ v, 0 < S.rank v → x v = S.rule v x

/-- The agreed state with the given entries of `b`, computed rank by rank. -/
def agreedState (b : V → α) (v : V) : α :=
  if 0 < S.rank v then
    S.rule v (fun u => if _hu : S.rank u < S.rank v then agreedState b u else b u)
  else b v
termination_by S.rank v

/-- The bound on the number of changes: `1 + ∑ bound u` over the observers `u` that a computed
observer reads, and `0` for given observers. -/
def bound (v : V) : ℕ :=
  if h : 0 < S.rank v then 1 + ∑ u ∈ (S.reads v).attach, bound u.1 else 0
termination_by S.rank v
decreasing_by exact S.reads_lt v h u.1 u.2

omit [DecidableEq V] in
/-- The bound of a given observer is `0`. -/
theorem bound_given {v : V} (hv : S.rank v = 0) : S.bound v = 0 := by
  rw [bound, dif_neg (by omega)]

omit [DecidableEq V] in
/-- The bound of a computed observer is one more than the bounds of the observers it reads. -/
theorem bound_computed {v : V} (hv : 0 < S.rank v) :
    S.bound v = 1 + ∑ u ∈ S.reads v, S.bound u := by
  rw [bound, dif_pos hv, Finset.sum_attach (S.reads v) S.bound]

omit [DecidableEq V] in
/-- The given entries of `agreedState b` are those of `b`. -/
theorem agreedState_given (b : V → α) {v : V} (hv : S.rank v = 0) : S.agreedState b v = b v := by
  rw [agreedState, if_neg (by omega)]

omit [DecidableEq V] in
/-- **(a), existence.**  `agreedState b` is agreed. -/
theorem agreedState_agreed (b : V → α) : S.Agreed (S.agreedState b) := by
  intro v hv
  rw [agreedState, if_pos hv]
  exact S.rule_local v _ _ (fun u hu => dif_pos (S.reads_lt v hv u hu))

omit [DecidableEq V] in
/-- **(a), uniqueness.**  Two agreed states with the same given entries are equal. -/
theorem agreed_unique {x y : V → α} (hx : S.Agreed x) (hy : S.Agreed y)
    (hb : ∀ v, S.rank v = 0 → x v = y v) : x = y := by
  suffices h : ∀ n, ∀ v, S.rank v < n → x v = y v from
    funext fun v => h _ v (Nat.lt_succ_self _)
  intro n
  induction n with
  | zero => exact fun v hv => absurd hv (Nat.not_lt_zero _)
  | succ n ih =>
    intro v hv
    by_cases h0 : 0 < S.rank v
    · rw [hx v h0, hy v h0]
      exact S.rule_local v x y (fun u hu => ih u (by have := S.reads_lt v h0 u hu; omega))
    · exact hb v (by omega)

omit [DecidableEq V] in
/-- **The edge fixes the inside, part (a).**  For given entries `b` there is exactly one agreed
state with these given entries. -/
theorem exists_unique_agreed (b : V → α) :
    ∃! x : V → α, S.Agreed x ∧ ∀ v, S.rank v = 0 → x v = b v :=
  ⟨S.agreedState b, ⟨S.agreedState_agreed b, fun _ hv => S.agreedState_given b hv⟩,
    fun _ ⟨hx, hxb⟩ => S.agreed_unique hx (S.agreedState_agreed b)
      (fun v hv => (hxb v hv).trans (S.agreedState_given b hv).symm)⟩

/-! ## Orders of work -/

/-- An attempt at `v`: a computed observer replaces its entry by the value of its rule; an attempt
at a given observer changes nothing. -/
def attempt (x : V → α) (v : V) : V → α :=
  if 0 < S.rank v then Function.update x v (S.rule v x) else x

/-- The state after the first `n` attempts of the order of work `s` from `x₀`. -/
def run (x₀ : V → α) (s : ℕ → V) : ℕ → V → α
  | 0 => x₀
  | n + 1 => S.attempt (run x₀ s n) (s n)

open Classical in
/-- One if attempt `T` of the work `x` changes the entry of `v`, zero otherwise. -/
noncomputable def inc (x : ℕ → V → α) (v : V) (T : ℕ) : ℕ := if x (T + 1) v = x T v then 0 else 1

omit [DecidableEq V] in
/-- An attempt that leaves the entry of `v` as it is counts zero. -/
theorem inc_of_eq {x : ℕ → V → α} {v : V} {T : ℕ} (h : x (T + 1) v = x T v) : inc x v T = 0 := by
  unfold inc
  exact if_pos h

omit [DecidableEq V] in
/-- An attempt that changes the entry of `v` counts one. -/
theorem inc_of_ne {x : ℕ → V → α} {v : V} {T : ℕ} (h : x (T + 1) v ≠ x T v) : inc x v T = 1 := by
  unfold inc
  exact if_neg h

/-- The number of attempts among the first `T` of the work `x` that change the entry of `v`. -/
noncomputable def changes (x : ℕ → V → α) (v : V) : ℕ → ℕ
  | 0 => 0
  | T + 1 => changes x v T + inc x v T

/-- An attempt at one observer leaves the entries of all others as they are. -/
theorem attempt_ne (x : V → α) {v u : V} (h : u ≠ v) : S.attempt x v u = x u := by
  unfold attempt
  split_ifs
  · exact Function.update_of_ne h _ _
  · rfl

/-- An attempt at a computed observer sets its entry to the value of its rule. -/
theorem attempt_self (x : V → α) {v : V} (hv : 0 < S.rank v) : S.attempt x v v = S.rule v x := by
  rw [attempt, if_pos hv, Function.update_self]

/-- An attempt at a given observer changes nothing. -/
theorem attempt_given (x : V → α) {v : V} (hv : S.rank v = 0) : S.attempt x v = x := by
  rw [attempt, if_neg (by omega)]

/-- No attempt changes a given entry. -/
theorem attempt_given_entry (x : V → α) (v : V) {u : V} (hu : S.rank u = 0) :
    S.attempt x v u = x u := by
  by_cases h : u = v
  · subst h
    rw [S.attempt_given x hu]
  · exact S.attempt_ne x h

/-- A given entry keeps its value in every order of work. -/
theorem run_given (x₀ : V → α) (s : ℕ → V) {u : V} (hu : S.rank u = 0) :
    ∀ n, S.run x₀ s n u = x₀ u
  | 0 => rfl
  | n + 1 => (S.attempt_given_entry _ _ hu).trans (run_given x₀ s hu n)

/-- A given observer never changes its entry. -/
theorem changes_given (x₀ : V → α) (s : ℕ → V) {u : V} (hu : S.rank u = 0) :
    ∀ T, changes (S.run x₀ s) u T = 0
  | 0 => rfl
  | T + 1 => by
    have h : S.run x₀ s (T + 1) u = S.run x₀ s T u := by
      rw [S.run_given x₀ s hu, S.run_given x₀ s hu]
    show changes (S.run x₀ s) u T + inc (S.run x₀ s) u T = 0
    rw [changes_given x₀ s hu T, inc_of_eq h]

omit [DecidableEq V] in
/-- One step of the count of changes. -/
theorem changes_succ (x : ℕ → V → α) (v : V) (T : ℕ) :
    changes x v (T + 1) = changes x v T + inc x v T := rfl

/-- **(b), the step.**  In every order of work a computed observer `v` changes its entry at most once
more than the observers it reads change theirs together, and no more often than they do while its
entry differs from its rule. -/
theorem changes_le_reads (x₀ : V → α) (s : ℕ → V) {v : V} (hv : 0 < S.rank v) : ∀ T,
    changes (S.run x₀ s) v T ≤ ∑ u ∈ S.reads v, changes (S.run x₀ s) u T + 1
      ∧ (S.run x₀ s T v ≠ S.rule v (S.run x₀ s T) →
        changes (S.run x₀ s) v T ≤ ∑ u ∈ S.reads v, changes (S.run x₀ s) u T)
  | 0 => by
    refine ⟨Nat.zero_le _, fun _ => ?_⟩
    exact Nat.zero_le _
  | T + 1 => by
    obtain ⟨i1, i2⟩ := changes_le_reads x₀ s hv T
    have hne : ∀ u ∈ S.reads v, u ≠ v := fun u hu e => by
      have := S.reads_lt v hv u hu
      rw [e] at this
      exact lt_irrefl _ this
    have hsum : ∑ u ∈ S.reads v, changes (S.run x₀ s) u (T + 1)
        = ∑ u ∈ S.reads v, changes (S.run x₀ s) u T
          + ∑ u ∈ S.reads v, inc (S.run x₀ s) u T :=
      Finset.sum_add_distrib
    have hx' : S.run x₀ s (T + 1) = S.attempt (S.run x₀ s T) (s T) := rfl
    rw [changes_succ, hsum, hx']
    by_cases hs : s T = v
    · -- the attempt is at `v`
      have hreads : ∀ u ∈ S.reads v, S.run x₀ s (T + 1) u = S.run x₀ s T u := fun u hu => by
        rw [hx', hs]
        exact S.attempt_ne _ (hne u hu)
      have hzero : ∑ u ∈ S.reads v, inc (S.run x₀ s) u T = 0 :=
        Finset.sum_eq_zero (fun u hu => inc_of_eq (hreads u hu))
      have hrule : S.rule v (S.attempt (S.run x₀ s T) (s T)) = S.rule v (S.run x₀ s T) :=
        S.rule_local v _ _ (fun u hu => by rw [← hx']; exact hreads u hu)
      have hself : S.attempt (S.run x₀ s T) (s T) v = S.rule v (S.run x₀ s T) := by
        rw [hs]
        exact S.attempt_self _ hv
      rw [hzero, Nat.add_zero, hrule, hself]
      refine ⟨?_, fun h => absurd rfl h⟩
      by_cases he : S.rule v (S.run x₀ s T) = S.run x₀ s T v
      · have h0 : S.run x₀ s (T + 1) v = S.run x₀ s T v := by rw [hx', hself, he]
        rw [inc_of_eq h0]
        omega
      · have h1 : S.run x₀ s (T + 1) v ≠ S.run x₀ s T v := by rw [hx', hself]; exact he
        rw [inc_of_ne h1]
        have := i2 (fun h => he h.symm)
        omega
    · -- the attempt is elsewhere
      have hattv : S.attempt (S.run x₀ s T) (s T) v = S.run x₀ s T v :=
        S.attempt_ne _ (Ne.symm hs)
      have hv' : S.run x₀ s (T + 1) v = S.run x₀ s T v := by rw [hx', hattv]
      rw [inc_of_eq hv', Nat.add_zero, hattv]
      by_cases hall : ∀ u ∈ S.reads v, S.run x₀ s (T + 1) u = S.run x₀ s T u
      · have hzero : ∑ u ∈ S.reads v, inc (S.run x₀ s) u T = 0 :=
          Finset.sum_eq_zero (fun u hu => inc_of_eq (hall u hu))
        have hrule : S.rule v (S.attempt (S.run x₀ s T) (s T)) = S.rule v (S.run x₀ s T) :=
          S.rule_local v _ _ (fun u hu => by rw [← hx']; exact hall u hu)
        rw [hzero, Nat.add_zero, hrule]
        exact ⟨i1, i2⟩
      · obtain ⟨u₀, hu₀, hch⟩ : ∃ u ∈ S.reads v, S.run x₀ s (T + 1) u ≠ S.run x₀ s T u := by
          by_contra hcon
          exact hall (fun u hu => by
            by_contra h
            exact hcon ⟨u, hu, h⟩)
        have hone : 1 ≤ ∑ u ∈ S.reads v, inc (S.run x₀ s) u T :=
          (inc_of_ne hch).symm.le.trans
            (Finset.single_le_sum (f := fun u => inc (S.run x₀ s) u T) (fun _ _ => Nat.zero_le _) hu₀)
        exact ⟨by omega, fun _ => by omega⟩

/-- **The edge fixes the inside, part (b), the count.**  In every order of work every observer
changes its entry at most `bound v` times. -/
theorem changes_le_bound (x₀ : V → α) (s : ℕ → V) (v : V) (T : ℕ) :
    changes (S.run x₀ s) v T ≤ S.bound v := by
  suffices h : ∀ n, ∀ v, S.rank v < n → changes (S.run x₀ s) v T ≤ S.bound v from
    h _ v (Nat.lt_succ_self _)
  intro n
  induction n with
  | zero => exact fun v hv => absurd hv (Nat.not_lt_zero _)
  | succ n ih =>
    intro v hv
    by_cases h0 : 0 < S.rank v
    · rw [S.bound_computed h0]
      have h1 := (S.changes_le_reads x₀ s h0 T).1
      have h2 : ∑ u ∈ S.reads v, changes (S.run x₀ s) u T ≤ ∑ u ∈ S.reads v, S.bound u :=
        Finset.sum_le_sum (fun u hu => ih u (by have := S.reads_lt v h0 u hu; omega))
      omega
    · rw [S.changes_given x₀ s (by omega) T]
      exact Nat.zero_le _

/-! ## Fair orders and the sweep -/

/-- A bounded monotone count is constant from some index on. -/
theorem eventually_const {f : ℕ → ℕ} (hf : Monotone f) {B : ℕ} (hB : ∀ n, f n ≤ B) :
    ∃ N, ∀ n, N ≤ n → f n = f N := by
  suffices h : ∀ k N₀, B ≤ f N₀ + k → ∃ N, ∀ n, N ≤ n → f n = f N from h B 0 (by omega)
  intro k
  induction k with
  | zero =>
    intro N₀ h
    exact ⟨N₀, fun n hn => le_antisymm ((hB n).trans (by omega)) (hf hn)⟩
  | succ k ih =>
    intro N₀ h
    by_cases hc : ∀ n, N₀ ≤ n → f n = f N₀
    · exact ⟨N₀, hc⟩
    · obtain ⟨n, hn, hne⟩ : ∃ n, N₀ ≤ n ∧ f n ≠ f N₀ := by
        by_contra hcon
        exact hc (fun n hn => by
          by_contra h
          exact hcon ⟨n, hn, h⟩)
      have hlt : f N₀ < f n := lt_of_le_of_ne (hf hn) (Ne.symm hne)
      exact ih n (by omega)

omit [DecidableEq V] in
/-- The count of changes does not decrease. -/
theorem changes_mono (x : ℕ → V → α) (v : V) : Monotone (changes x v) :=
  monotone_nat_of_le_succ (fun T => by rw [changes_succ]; exact Nat.le_add_right _ _)

/-- A fair order of work: no observer is passed over for ever while its repair stays possible. -/
def Fair (x₀ : V → α) (s : ℕ → V) : Prop :=
  ∀ v n₀, (∀ n, n₀ ≤ n → S.attempt (S.run x₀ s n) v ≠ S.run x₀ s n) → ∃ n, n₀ ≤ n ∧ s n = v

/-- **The edge fixes the inside, part (b), fair work.**  With finitely many observers every fair
order of work is constant from some attempt on, at the agreed state with the given entries of the
start. -/
theorem fair_ends [Fintype V] (x₀ : V → α) (s : ℕ → V) (hfair : S.Fair x₀ s) :
    ∃ N, ∀ n, N ≤ n → S.run x₀ s n = S.agreedState x₀ := by
  classical
  have hev : ∀ v, ∃ N, ∀ n, N ≤ n → changes (S.run x₀ s) v n = changes (S.run x₀ s) v N :=
    fun v => eventually_const (changes_mono _ v) (fun n => S.changes_le_bound x₀ s v n)
  choose Nv hNv using hev
  set N := Finset.univ.sup Nv with hN
  have hstep : ∀ n, N ≤ n → S.run x₀ s (n + 1) = S.run x₀ s n := by
    intro n hn
    funext v
    have hle : Nv v ≤ n := (Finset.le_sup (Finset.mem_univ v)).trans hn
    have e1 := hNv v n hle
    have e2 := hNv v (n + 1) (hle.trans (Nat.le_succ n))
    by_contra hc
    rw [changes_succ, inc_of_ne hc] at e2
    omega
  have hconst : ∀ n, N ≤ n → S.run x₀ s n = S.run x₀ s N := by
    intro n hn
    induction n, hn using Nat.le_induction with
    | base => rfl
    | succ n hn ih => rw [hstep n hn, ih]
  have hagreed : S.Agreed (S.run x₀ s N) := by
    intro v hv
    by_contra hne
    obtain ⟨n, hn, hsn⟩ := hfair v N (fun n hn heq => by
      rw [hconst n hn] at heq
      have := congrFun heq v
      rw [S.attempt_self _ hv] at this
      exact hne this.symm)
    have h1 := hstep n hn
    have h2 : S.run x₀ s (n + 1) = S.attempt (S.run x₀ s n) v := by
      rw [← hsn]
      rfl
    rw [h2, hconst n hn] at h1
    have := congrFun h1 v
    rw [S.attempt_self _ hv] at this
    exact hne this.symm
  refine ⟨N, fun n hn => ?_⟩
  rw [hconst n hn]
  exact S.agreed_unique hagreed (S.agreedState_agreed x₀)
    (fun v hv => (S.run_given x₀ s hv N).trans (S.agreedState_given x₀ hv).symm)

/-- **The edge fixes the inside, part (b), the sweep.**  One sweep through a list of observers in
order of rank that names every computed observer ends at the agreed state with the given entries of
the start. -/
theorem sweep_eq (x₀ : V → α) (l : List V) (hl : l.Pairwise (fun a b => S.rank a ≤ S.rank b))
    (hall : ∀ v, 0 < S.rank v → v ∈ l) : l.foldl S.attempt x₀ = S.agreedState x₀ := by
  suffices h : ∀ (l : List V) (x : V → α), l.Pairwise (fun a b => S.rank a ≤ S.rank b) →
      (∀ v, S.rank v = 0 → x v = x₀ v) →
      (∀ v, 0 < S.rank v → v ∉ l → x v = S.agreedState x₀ v) →
      l.foldl S.attempt x = S.agreedState x₀ from
    h l x₀ hl (fun _ _ => rfl) (fun v hv hvl => absurd (hall v hv) hvl)
  intro l
  induction l with
  | nil =>
    intro x _ hg hc
    show x = S.agreedState x₀
    funext v
    by_cases hv : 0 < S.rank v
    · exact hc v hv List.not_mem_nil
    · rw [hg v (by omega), S.agreedState_given x₀ (by omega)]
  | cons a l ih =>
    intro x hp hg hc
    obtain ⟨ha, hp'⟩ := List.pairwise_cons.mp hp
    refine ih (S.attempt x a) hp' (fun v hv => (S.attempt_given_entry x a hv).trans (hg v hv)) ?_
    intro v hv hvl
    by_cases hva : v = a
    · subst hva
      rw [S.attempt_self x hv, (S.agreedState_agreed x₀) v hv]
      refine S.rule_local v _ _ (fun u hu => ?_)
      have hlt := S.reads_lt v hv u hu
      by_cases hu0 : 0 < S.rank u
      · refine hc u hu0 (fun hmem => ?_)
        rcases List.mem_cons.mp hmem with e | hmem'
        · rw [e] at hlt
          exact lt_irrefl _ hlt
        · have := ha u hmem'
          omega
      · rw [hg u (by omega), S.agreedState_given x₀ (by omega)]
    · rw [S.attempt_ne x hva]
      exact hc v hv (fun hmem => by
        rcases List.mem_cons.mp hmem with e | hmem'
        · exact hva e
        · exact hvl hmem')

end Ranked

end OPH.RankedRepair

assert_no_sorry OPH.RankedRepair.Ranked.exists_unique_agreed
assert_no_sorry OPH.RankedRepair.Ranked.changes_le_reads
assert_no_sorry OPH.RankedRepair.Ranked.changes_le_bound
assert_no_sorry OPH.RankedRepair.Ranked.fair_ends
assert_no_sorry OPH.RankedRepair.Ranked.sweep_eq

#print axioms OPH.RankedRepair.Ranked.exists_unique_agreed
#print axioms OPH.RankedRepair.Ranked.changes_le_bound
#print axioms OPH.RankedRepair.Ranked.fair_ends
#print axioms OPH.RankedRepair.Ranked.sweep_eq
