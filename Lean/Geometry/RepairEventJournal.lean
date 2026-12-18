import Geometry.ObserverReceiptShells
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Zify
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

set_option autoImplicit false

/-!
# Multi-round settling and repair-event observer journals

WHAT IS PROVED.

(1) **Multi-round strict settling terminates with zero strict pairs left (`MultiRoundSettling`).**
On any finite set of cells `V` with integer loads `load : V → ℕ`, a strict load-evening step across
two distinct cells `u ≠ v` with `load u ≥ load v + 2` transfers one unit (`load u - 1`, `load v + 1`),
preserves total load, and strictly lowers the quadratic Lyapunov unevenness `μ = ∑ x, load x ^ 2` by
`2 * (load u - load v - 1) ≥ 2` (`strictStep_drops_mu`). Therefore strict repair is well-founded
(`strictStep_wf`), and every finite initial configuration normalizes in finitely many strict steps to
a strictly quiet state with zero remaining uneven seams (`strict_settling_normalizes`).

(2) **Multi-round causal DAG confluence (`MultiRoundDAG`).**
When multi-round seam comparisons carry a strict local priority order on incident `(round, seam)`
events (for example `(round, ballot_priority)` across any number of rounds), disjoint ready events
commute (`commute`), and all legal asynchronous runs from a common start that reach a normal form agree
on the terminal state and multi-round receipts (`one_outcome`). For a finite schedule, a state is
terminal exactly when all scheduled events are written (`written_iff`).

(3) **Repair-event versioned journals (`RepairEventJournal`).**
Every cell `o` records its actual local repair event `ev o r` at every round `r : ℕ` (strict repairs,
charge transfers, pair formations, and local detector clicks) into its versioned journal, while
merging its neighbours' previous versions one contact per round. On every graph `G`:
- Version `R` of observer `i`'s journal holds `(origin, r, val)` if and only if `origin` is
  reachable from `i`, `r + G.dist i origin ≤ R`, and `val = ev origin r` (`eventEntry_iff_causal_cone`).
- The `r = 0` slice recovers the initial-load contact ball (`r = 0`), while `r ≥ 1` carries the
  complete causal past cone of dynamical repair events.
- Any two observers agree on every repair event in the overlap of their past cones
  (`eventJournal_overlap_agree`).
- Unlike initial-load-only journals, repair-event journals strictly distinguish repair laws whenever
  two laws differ at any reachable event `(origin, r)` (`eventJournal_law_sensitive`).
- Asynchronous local publishing to any finite version horizon `H` is confluent. Runs with the same start
  reaching normal form give identical repair-event journals at every observer (`async_eventJournal_confluence`).

WHAT IS NOT PROVED.  A specific quantum field continuum limit, physical clock normalization, or
gravitational backreaction is outside this combinatorial and order-theoretic module.

Axiom audit.  Only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`) appear.
-/

namespace OPH.RepairEventJournal

open scoped BigOperators
open OPH.ObserverReceiptShells Relation

/-- Terminality as in ObservableNormalForms.Exact, specialized to the local step relation. -/
abbrev IsNormalForm {Q : Type*} (r : Q → Q → Prop) (x : Q) : Prop :=
  ∀ y : Q, ¬ r x y

/-! ## Part 1: Multi-round strict settling halts with zero strict pairs left -/

section MultiRoundSettling

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Quadratic Lyapunov unevenness `μ(load) = ∑ x, load x ^ 2`. -/
def unevenness (load : V → ℕ) : ℕ :=
  ∑ x : V, load x ^ 2

/-- Transfer one unit from `u` to `v`. -/
def transfer (load : V → ℕ) (u v : V) : V → ℕ :=
  Function.update (Function.update load u (load u - 1)) v (load v + 1)

/-- One strict repair step across an adjacent pair with `load u ≥ load v + 2`. -/
def StrictStep (G : SimpleGraph V) (x y : V → ℕ) : Prop :=
  ∃ u v, G.Adj u v ∧ x v + 2 ≤ x u ∧ y = transfer x u v

/-- A configuration is strictly quiet when no adjacent pair differs by two or more. -/
def StrictlyQuiet (G : SimpleGraph V) (x : V → ℕ) : Prop :=
  ∀ u v, G.Adj u v → x u < x v + 2

/-- Arithmetic core: transferring one unit from `a` to `b` with `b + 2 ≤ a` drops `a^2 + b^2`
by at least `2`. -/
theorem pair_sq_drop {a b : ℕ} (h : b + 2 ≤ a) :
    (a - 1) ^ 2 + (b + 1) ^ 2 + 2 ≤ a ^ 2 + b ^ 2 := by
  have ha : 1 ≤ a := by omega
  zify [ha]
  nlinarith

/-- Every strict repair conserves total load. -/
theorem strictStep_conserves_load {G : SimpleGraph V} {x y : V → ℕ}
    (h : StrictStep G x y) : (∑ z : V, y z) = ∑ z : V, x z := by
  obtain ⟨u, v, hadj, hgap, rfl⟩ := h
  have hne : u ≠ v := hadj.ne
  have hu_mem : u ∈ (Finset.univ : Finset V) := Finset.mem_univ u
  have hv_mem : v ∈ (Finset.univ.erase u : Finset V) := Finset.mem_erase.mpr ⟨hne.symm, Finset.mem_univ v⟩
  have hsum_y : (∑ z : V, transfer x u v z) =
      transfer x u v u + (transfer x u v v + ∑ z ∈ (Finset.univ.erase u).erase v, transfer x u v z) := by
    rw [← Finset.add_sum_erase _ _ hu_mem, ← Finset.add_sum_erase _ _ hv_mem]
  have hsum_x : (∑ z : V, x z) =
      x u + (x v + ∑ z ∈ (Finset.univ.erase u).erase v, x z) := by
    rw [← Finset.add_sum_erase _ _ hu_mem, ← Finset.add_sum_erase _ _ hv_mem]
  have hrest : (∑ z ∈ (Finset.univ.erase u).erase v, transfer x u v z) =
      ∑ z ∈ (Finset.univ.erase u).erase v, x z := by
    refine Finset.sum_congr rfl fun z hz => ?_
    have hzv : z ≠ v := (Finset.mem_erase.mp hz).1
    have hzu : z ≠ u := (Finset.mem_erase.mp (Finset.mem_erase.mp hz).2).1
    simp [transfer, hzv, hzu]
  have htu : transfer x u v u = x u - 1 := by simp [transfer, hne]
  have htv : transfer x u v v = x v + 1 := by simp [transfer]
  rw [hsum_y, hsum_x, hrest, htu, htv]
  omega

/-- Every strict repair lowers the quadratic unevenness `μ` by at least two. -/
theorem strictStep_drops_mu {G : SimpleGraph V} {x y : V → ℕ}
    (h : StrictStep G x y) : unevenness y + 2 ≤ unevenness x := by
  obtain ⟨u, v, hadj, hgap, rfl⟩ := h
  have hne : u ≠ v := hadj.ne
  have hu_mem : u ∈ (Finset.univ : Finset V) := Finset.mem_univ u
  have hv_mem : v ∈ (Finset.univ.erase u : Finset V) := Finset.mem_erase.mpr ⟨hne.symm, Finset.mem_univ v⟩
  unfold unevenness
  have hsum_y : (∑ z : V, transfer x u v z ^ 2) =
      transfer x u v u ^ 2 + (transfer x u v v ^ 2 + ∑ z ∈ (Finset.univ.erase u).erase v, transfer x u v z ^ 2) := by
    rw [← Finset.add_sum_erase _ _ hu_mem, ← Finset.add_sum_erase _ _ hv_mem]
  have hsum_x : (∑ z : V, x z ^ 2) =
      x u ^ 2 + (x v ^ 2 + ∑ z ∈ (Finset.univ.erase u).erase v, x z ^ 2) := by
    rw [← Finset.add_sum_erase _ _ hu_mem, ← Finset.add_sum_erase _ _ hv_mem]
  have hrest : (∑ z ∈ (Finset.univ.erase u).erase v, transfer x u v z ^ 2) =
      ∑ z ∈ (Finset.univ.erase u).erase v, x z ^ 2 := by
    refine Finset.sum_congr rfl fun z hz => ?_
    have hzv : z ≠ v := (Finset.mem_erase.mp hz).1
    have hzu : z ≠ u := (Finset.mem_erase.mp (Finset.mem_erase.mp hz).2).1
    simp [transfer, hzv, hzu]
  have htu : transfer x u v u = x u - 1 := by simp [transfer, hne]
  have htv : transfer x u v v = x v + 1 := by simp [transfer]
  have hdrop := pair_sq_drop hgap
  rw [hsum_y, hsum_x, hrest, htu, htv]
  omega

/-- Strict repair is well-founded on every finite contact graph. -/
theorem strictStep_wf (G : SimpleGraph V) : WellFounded fun y x : V → ℕ => StrictStep G x y :=
  Subrelation.wf (fun {_ _} h => Nat.lt_of_lt_of_le (by omega) (strictStep_drops_mu h))
    (measure unevenness).wf

omit [Fintype V] in
/-- Normal forms of `StrictStep` are precisely strictly quiet states (zero strict pairs left). -/
theorem isNormalForm_strictStep_iff (G : SimpleGraph V) (x : V → ℕ) :
    IsNormalForm (StrictStep G) x ↔ StrictlyQuiet G x := by
  constructor
  · intro hn u v hadj
    by_contra hc
    have hgap : x v + 2 ≤ x u := by omega
    exact hn (transfer x u v) ⟨u, v, hadj, hgap, rfl⟩
  · rintro hq y ⟨u, v, hadj, hgap, _⟩
    have := hq u v hadj
    omega

/-- Every finite load configuration settles in finitely many strict steps to a strictly quiet
state with zero remaining uneven seams. -/
theorem strict_settling_normalizes (G : SimpleGraph V) (x : V → ℕ) :
    ∃ y, ReflTransGen (StrictStep G) x y ∧ StrictlyQuiet G y := by
  induction x using (strictStep_wf G).induction with
  | _ x ih =>
    by_cases h : ∃ y, StrictStep G x y
    · obtain ⟨y, hy⟩ := h
      obtain ⟨z, hz, hq⟩ := ih y hy
      exact ⟨z, .head hy hz, hq⟩
    · refine ⟨x, .refl, (isNormalForm_strictStep_iff G x).mp ?_⟩
      intro y hy
      exact h ⟨y, hy⟩

end MultiRoundSettling

/-! ## Part 2: Multi-round causal DAG confluence -/

namespace MultiRoundDAG

variable {V K S R : Type*}

/-- Multi-round contacts: each scheduled event `k : K` acts on two distinct cells `one k`, `two k`
at a scheduled round and priority `rank k` that strictly orders every two incident events. -/
structure ScheduleDAG (V K : Type*) where
  one : K → V
  two : K → V
  rank : K → ℕ
  strict : ∀ k l,
    (one k = one l ∨ one k = two l ∨ two k = one l ∨ two k = two l) →
    rank k = rank l → k = l

namespace ScheduleDAG

variable (d : ScheduleDAG V K)

def Meet (k l : K) : Prop :=
  d.one k = d.one l ∨ d.one k = d.two l ∨ d.two k = d.one l ∨ d.two k = d.two l

theorem Meet.symm {k l : K} (h : d.Meet k l) : d.Meet l k := by
  rcases h with h | h | h | h
  · exact .inl h.symm
  · exact .inr (.inr (.inl h.symm))
  · exact .inr (.inl h.symm)
  · exact .inr (.inr (.inr h.symm))

end ScheduleDAG

/-- Current cell states paired with the accumulated log of multi-round seam receipts. -/
abbrev State (V K S R : Type*) := (V → S) × (K → Option R)

variable [DecidableEq V] [DecidableEq K] (d : ScheduleDAG V K) (w : K → S → S → (S × S) × R)

def Ready (x : State V K S R) (k : K) : Prop :=
  x.2 k = none ∧ ∀ l, d.Meet k l → d.rank l < d.rank k → (x.2 l).isSome

def fire (x : State V K S R) (k : K) : State V K S R :=
  let res := w k (x.1 (d.one k)) (x.1 (d.two k))
  (Function.update (Function.update x.1 (d.one k) res.1.1) (d.two k) res.1.2,
    Function.update x.2 k (some res.2))

def Step (x y : State V K S R) : Prop := ∃ k, Ready d x k ∧ y = fire d w x k

variable {d w}

omit [DecidableEq V] [DecidableEq K] in
theorem apart {x : State V K S R} {k l : K} (hk : Ready d x k) (hl : Ready d x l)
    (h : k ≠ l) : ¬ d.Meet k l := by
  intro m
  rcases lt_trichotomy (d.rank k) (d.rank l) with hlt | heq | hlt
  · simpa [hk.1] using hl.2 k (ScheduleDAG.Meet.symm d m) hlt
  · exact h (d.strict k l m heq)
  · simpa [hl.1] using hk.2 l m hlt

theorem ready_after {x : State V K S R} {k l : K} (h : l ≠ k) (hl : Ready d x l) :
    Ready d (fire d w x k) l := by
  refine ⟨by simpa [fire, h] using hl.1, fun m hm hp => ?_⟩
  by_cases e : m = k
  · simp [fire, e]
  · simpa [fire, e] using hl.2 m hm hp

theorem commute {x : State V K S R} {k l : K} (hk : Ready d x k) (hl : Ready d x l)
    (h : k ≠ l) : fire d w (fire d w x k) l = fire d w (fire d w x l) k := by
  have far := apart hk hl h
  simp only [ScheduleDAG.Meet, not_or] at far
  obtain ⟨h1, h2, h3, h4⟩ := far
  refine Prod.ext (funext fun v => ?_) (funext fun m => ?_)
  · simp only [fire, Function.update_apply]
    split_ifs <;> simp_all
  · simp only [fire, Function.update_apply]
    split_ifs <;> simp_all

theorem fork {x y z : State V K S R} (hy : Step d w x y) (hz : Step d w x z) :
    ∃ u, ReflGen (Step d w) y u ∧ ReflTransGen (Step d w) z u := by
  obtain ⟨k, hk, rfl⟩ := hy
  obtain ⟨l, hl, rfl⟩ := hz
  by_cases h : k = l
  · subst h
    exact ⟨_, .refl, .refl⟩
  · exact ⟨_, .single ⟨l, ready_after (Ne.symm h) hl, rfl⟩,
      .single ⟨k, ready_after h hk, commute hk hl h⟩⟩

/-- **Multi-round schedule confluence.** Every two asynchronous topological schedules of a
multi-round settling DAG terminate at the exact same stocks and full receipt log. -/
theorem one_outcome {x y z : State V K S R} (hy : ReflTransGen (Step d w) x y)
    (hz : ReflTransGen (Step d w) x z) (ny : IsNormalForm (Step d w) y)
    (nz : IsNormalForm (Step d w) z) : y = z := by
  obtain ⟨u, hyu, hzu⟩ := church_rosser (fun _ _ _ => fork) hy hz
  have stay : ∀ {a}, IsNormalForm (Step d w) a → ReflTransGen (Step d w) a u → a = u := by
    intro a na h
    rcases h.cases_head with h | ⟨b, hb, _⟩
    · exact h
    · exact absurd hb (na b)
  exact (stay ny hyu).trans (stay nz hzu).symm

section FiniteDAG

variable [Fintype K]

/-- The multi-round DAG stops precisely when every scheduled contact event has executed. -/
theorem written_iff (x : State V K S R) :
    IsNormalForm (Step d w) x ↔ ∀ k, (x.2 k).isSome := by
  constructor
  · intro hn
    by_contra hc
    obtain ⟨j, hj⟩ := not_forall.mp hc
    classical
    obtain ⟨k, hk, hmin⟩ :=
      (Finset.univ.filter fun k => ¬ (x.2 k).isSome).exists_min_image d.rank ⟨j, by simpa using hj⟩
    refine hn _ ⟨k, ⟨by simpa using hk, fun l _ hl => ?_⟩, rfl⟩
    by_contra h
    exact absurd (hmin l (by simpa using h)) (not_le.mpr hl)
  · rintro h _ ⟨k, hk, _⟩
    simpa [hk.1] using h k

end FiniteDAG

end MultiRoundDAG

/-! ## Part 3: Repair-event versioned observer journals -/

section EventJournals

variable {V E : Type*} (G : SimpleGraph V) (ev : V → ℕ → E)

/-- Version `R` of `home`'s repair-event journal holds `(origin, r, val)`:
- At version `0`, `home` records its own round-`0` event `ev home 0`.
- At version `R + 1`, `home` appends its own round-`R + 1` local repair event `ev home (R + 1)`,
  retains its version-`R` entries, and copies every entry in any neighbour's version-`R` journal. -/
def EventEntry : ℕ → V → V → ℕ → E → Prop
  | 0, home, origin, r, val => home = origin ∧ r = 0 ∧ val = ev home 0
  | R + 1, home, origin, r, val =>
      (home = origin ∧ r = R + 1 ∧ val = ev home (R + 1)) ∨
      EventEntry R home origin r val ∨
      ∃ peer, G.Adj home peer ∧ EventEntry R peer origin r val

variable {G ev}

/-- Monotonicity: once a repair event enters a journal, it stays in every later version. -/
theorem eventEntry_mono {R S : ℕ} (hRS : R ≤ S) {home origin : V} {r : ℕ} {val : E}
    (h : EventEntry G ev R home origin r val) : EventEntry G ev S home origin r val := by
  induction hRS with
  | refl => exact h
  | step _ ih => exact .inr (.inl ih)

/-- **Causal-cone characterization of repair-event journals.**
Version `R` of observer `home`'s journal contains `(origin, r, val)` if and only if
`origin` is reachable from `home`, `r + G.dist home origin ≤ R`, and `val = ev origin r`. -/
theorem eventEntry_iff_causal_cone {R : ℕ} {home origin : V} {r : ℕ} {val : E} :
    EventEntry G ev R home origin r val ↔
      G.Reachable home origin ∧ r + G.dist home origin ≤ R ∧ val = ev origin r := by
  induction R generalizing home with
  | zero =>
    constructor
    · rintro ⟨rfl, rfl, rfl⟩
      exact ⟨SimpleGraph.Reachable.refl home, by simp, rfl⟩
    · rintro ⟨hreach, hle, rfl⟩
      have hr0 : r = 0 := by omega
      have hd0 : G.dist home origin = 0 := by omega
      have heq : home = origin := (SimpleGraph.dist_eq_zero_iff_eq_or_not_reachable.mp hd0).resolve_right
        (not_not.mpr hreach)
      subst heq; subst hr0
      exact ⟨rfl, rfl, rfl⟩
  | succ R ih =>
    constructor
    · rintro (⟨rfl, rfl, rfl⟩ | hkeep | ⟨peer, hadj, hpeer⟩)
      · exact ⟨SimpleGraph.Reachable.refl home, by simp, rfl⟩
      · obtain ⟨hreach, hle, hval⟩ := ih.mp hkeep
        exact ⟨hreach, by omega, hval⟩
      · obtain ⟨hreach, hle, hval⟩ := ih.mp hpeer
        have hr' : G.Reachable home origin := hadj.reachable.trans hreach
        have htri : G.dist home origin ≤ 1 + G.dist peer origin := by
          have := hadj.reachable.dist_triangle_left origin
          have hadj_d : G.dist home peer = 1 := SimpleGraph.dist_eq_one_iff_adj.mpr hadj
          omega
        exact ⟨hr', by omega, hval⟩
    · rintro ⟨hreach, hle, rfl⟩
      by_cases hlast : r + G.dist home origin ≤ R
      · exact .inr (.inl (ih.mpr ⟨hreach, hlast, rfl⟩))
      · have heqR : r + G.dist home origin = R + 1 := by omega
        by_cases hsame : home = origin
        · subst hsame
          have hrR : r = R + 1 := by simpa using heqR
          subst hrR
          exact .inl ⟨rfl, rfl, rfl⟩
        · obtain ⟨p, hp⟩ := hreach.exists_walk_length_eq_dist
          cases p with
          | nil => exact absurd rfl hsame
          | @cons _ peer _ hadj tail =>
            have hpr : G.Reachable peer origin := ⟨tail⟩
            have hplen : G.dist peer origin ≤ tail.length := G.dist_le tail
            have hlen : tail.length + 1 = G.dist home origin := by simpa using hp
            have hpeer_le : r + G.dist peer origin ≤ R := by omega
            exact .inr (.inr ⟨peer, hadj, ih.mpr ⟨hpr, hpeer_le, rfl⟩⟩)

/-- The `r = 0` slice of a repair-event journal recovers the contact-ball theorem
`ObserverReceiptShells.holds_iff_graph_ball`. -/
theorem eventEntry_round_zero_iff {R : ℕ} {home origin : V} {val : E} :
    EventEntry G ev R home origin 0 val ↔
      Holds G R home origin ∧ val = ev origin 0 := by
  rw [eventEntry_iff_causal_cone, holds_iff_graph_ball]
  simp [and_assoc]

/-- **Overlap agreement.** Any two observers holding an entry for `(origin, r)` at any two
versions `R` and `S` agree identically on the recorded repair event. -/
theorem eventJournal_overlap_agree {R S r : ℕ} {i j origin : V} {a b : E}
    (hi : EventEntry G ev R i origin r a) (hj : EventEntry G ev S j origin r b) :
    a = b :=
  (eventEntry_iff_causal_cone.mp hi).2.2.trans (eventEntry_iff_causal_cone.mp hj).2.2.symm

/-- **Sensitivity to the repair law.** Unlike initial-load-only journals, if two repair laws
`ev₁` and `ev₂` produce different outcomes at any reachable event `(origin, r)`, then observer
`i`'s version-`R` journal distinguishes them for every `R ≥ r + G.dist i origin`. -/
theorem eventJournal_law_sensitive {ev₁ ev₂ : V → ℕ → E} {i origin : V} {r R : ℕ}
    (hreach : G.Reachable i origin) (hle : r + G.dist i origin ≤ R)
    (hdiff : ev₁ origin r ≠ ev₂ origin r) :
    EventEntry G ev₁ R i origin r (ev₁ origin r) ∧
      ¬ EventEntry G ev₂ R i origin r (ev₁ origin r) := by
  refine ⟨eventEntry_iff_causal_cone.mpr ⟨hreach, hle, rfl⟩, fun h => ?_⟩
  exact hdiff (eventEntry_iff_causal_cone.mp h).2.2

end EventJournals

/-! ## Part 4: Asynchronous publishing confluence for repair-event journals -/

namespace AsyncEventJournal

variable {V E : Type*} [DecidableEq V]

/-- Asynchronous publishing state: each observer `i` has published up to local version `ver i`,
bounded by a common finite horizon `H`. An observer `i` is ready to publish version `ver i + 1`
when `ver i < H` and every neighbour has already published at least version `ver i`. -/
def Ready (G : SimpleGraph V) (H : ℕ) (ver : V → ℕ) (i : V) : Prop :=
  ver i < H ∧ ∀ peer, G.Adj i peer → ver i ≤ ver peer

def publish (ver : V → ℕ) (i : V) : V → ℕ :=
  Function.update ver i (ver i + 1)

def Step (G : SimpleGraph V) (H : ℕ) (x y : V → ℕ) : Prop :=
  ∃ i, Ready G H x i ∧ y = publish x i

theorem ready_after {G : SimpleGraph V} {H : ℕ} {x : V → ℕ} {i j : V}
    (hne : j ≠ i) (hj : Ready G H x j) : Ready G H (publish x i) j := by
  refine ⟨by simpa [publish, hne] using hj.1, fun peer hadj => ?_⟩
  rw [publish, Function.update_of_ne hne]
  by_cases hp : peer = i
  · subst hp
    have := hj.2 peer hadj
    simp only [Function.update_self]
    omega
  · rw [Function.update_of_ne hp]
    exact hj.2 peer hadj

theorem fork {G : SimpleGraph V} {H : ℕ} {x y z : V → ℕ}
    (hy : Step G H x y) (hz : Step G H x z) :
    ∃ u, ReflGen (Step G H) y u ∧ ReflTransGen (Step G H) z u := by
  obtain ⟨i, hi, rfl⟩ := hy
  obtain ⟨j, hj, rfl⟩ := hz
  by_cases h : j = i
  · subst h
    exact ⟨_, .refl, .refl⟩
  · refine ⟨publish (publish x i) j,
      .single ⟨j, ready_after h hj, rfl⟩,
      .single ⟨i, ready_after (Ne.symm h) hi, ?_⟩⟩
    simp only [publish, Function.update_of_ne h, Function.update_of_ne (Ne.symm h)]
    exact Function.update_comm (Ne.symm h) _ _ _

/-- Every two asynchronous publishing schedules reaching horizon normal forms end at the exact
same version vector and hence identical repair-event journals at every observer. -/
theorem async_version_unique {G : SimpleGraph V} {H : ℕ} {x y z : V → ℕ}
    (hy : ReflTransGen (Step G H) x y) (hz : ReflTransGen (Step G H) x z)
    (ny : IsNormalForm (Step G H) y) (nz : IsNormalForm (Step G H) z) : y = z := by
  obtain ⟨u, hyu, hzu⟩ := church_rosser (fun _ _ _ => fork) hy hz
  have stay : ∀ {a}, IsNormalForm (Step G H) a → ReflTransGen (Step G H) a u → a = u := by
    intro a na h
    rcases h.cases_head with h | ⟨b, hb, _⟩
    · exact h
    · exact absurd hb (na b)
  exact (stay ny hyu).trans (stay nz hzu).symm

/-- Corollary: any two asynchronous publishing runs from the same start to normal form yield
identical repair-event journals at every observer, origin, round, and value. -/
theorem async_eventJournal_confluence {G : SimpleGraph V} {H : ℕ} (ev : V → ℕ → E)
    {x y z : V → ℕ}
    (hy : ReflTransGen (Step G H) x y) (hz : ReflTransGen (Step G H) x z)
    (ny : IsNormalForm (Step G H) y) (nz : IsNormalForm (Step G H) z)
    (i origin : V) (r : ℕ) (val : E) :
    EventEntry G ev (y i) i origin r val ↔ EventEntry G ev (z i) i origin r val := by
  rw [async_version_unique hy hz ny nz]

section FiniteHorizon

variable [Fintype V]

/-- On a finite sphere, asynchronous publishing terminates precisely when every observer has
reached the target horizon `H` (no deadlock). -/
theorem normal_iff_horizon {G : SimpleGraph V} {H : ℕ} (x : V → ℕ)
    (hbound : ∀ i, x i ≤ H) :
    IsNormalForm (Step G H) x ↔ ∀ i, x i = H := by
  constructor
  · intro hn i
    by_contra hne
    have hlt : x i < H := lt_of_le_of_ne (hbound i) hne
    classical
    obtain ⟨m, hm, hmin⟩ :=
      (Finset.univ.filter fun v => x v < H).exists_min_image x ⟨i, by simpa using hlt⟩
    refine hn _ ⟨m, ⟨by simpa using hm, fun peer _ => ?_⟩, rfl⟩
    by_cases hp : x peer < H
    · exact hmin peer (by simpa using hp)
    · have := hbound peer
      have : x m < H := by simpa using hm
      omega
  · rintro h _ ⟨i, hi, _⟩
    have := hi.1
    rw [h i] at this
    exact lt_irrefl H this

end FiniteHorizon

end AsyncEventJournal

#print axioms strictStep_conserves_load
#print axioms strictStep_drops_mu
#print axioms strictStep_wf
#print axioms strict_settling_normalizes
#print axioms MultiRoundDAG.one_outcome
#print axioms MultiRoundDAG.written_iff
#print axioms eventEntry_iff_causal_cone
#print axioms eventEntry_round_zero_iff
#print axioms eventJournal_overlap_agree
#print axioms eventJournal_law_sensitive
#print axioms AsyncEventJournal.async_eventJournal_confluence
#print axioms AsyncEventJournal.normal_iff_horizon

end OPH.RepairEventJournal
