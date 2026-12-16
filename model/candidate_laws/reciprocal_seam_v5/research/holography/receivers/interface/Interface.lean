import Mathlib.Data.Finset.Card
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Real.Basic
import Mathlib.Data.Option.Basic
import Mathlib.Logic.Equiv.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
# First reports from a comparison interface

The root is a fixed receiver. A route is traced outwards from that receiver
towards an origin, so its first slot is the ingress measured at the root.
The relation compares candidate reports by version, then by first slot.
-/
set_option autoImplicit false

namespace ReciprocalSeamV5.Interface

structure Panel (V : Type*) where
  edge : V → V → Prop
  root : V
  native : V → ℕ

structure Mark where
  stamp : ℕ
  slot : ℕ

def Before (a b : Mark) : Prop :=
  a.stamp ≤ b.stamp ∧ (a.stamp = b.stamp → a.slot ≤ b.slot)

theorem Before.trans {a b c : Mark} (h : Before a b) (k : Before b c) : Before a c := by
  rcases h with ⟨h₁,h₂⟩
  rcases k with ⟨k₁,k₂⟩
  exact ⟨h₁.trans k₁, fun e => (h₂ (by omega)).trans (k₂ (by omega))⟩

theorem Before.same {a b : Mark} (h : Before a b) (k : Before b a) : a = b := by
  have e := Nat.le_antisymm h.1 k.1
  have f := Nat.le_antisymm (h.2 e) (k.2 e.symm)
  cases a
  cases b
  simp_all

variable {V : Type*} {g : Panel V} {U S : Set V} {I T : V → Mark}

def hop (g : Panel V) (y : V) (a : Mark) : Mark :=
  ⟨a.stamp+1, if a.stamp=0 then g.native y else a.slot⟩

theorem keep {a b : Mark} (y : V) (h : Before a b) :
    Before (hop g y a) (hop g y b) := by
  refine ⟨Nat.succ_le_succ h.1,fun e => ?_⟩
  have eq := Nat.succ.inj e
  simp only [hop, eq]
  split
  · exact le_rfl
  · exact h.2 eq

/-- Seed, target, resulting report and number of in-domain continuations. -/
inductive Route (g : Panel V) (U S : Set V) (I : V → Mark) :
    V → V → Mark → ℕ → Prop
  | seed {x} : x ∈ U → x ∈ S → Route g U S I x x (I x) 0
  | next {b x y a n} : Route g U S I b x a n → g.edge x y → y ∈ U →
      Route g U S I b y (hop g y a) (n+1)

def Wins (g : Panel V) (U S : Set V) (I : V → Mark) (x : V) (a : Mark) : Prop :=
  (∃ b n, Route g U S I b x a n) ∧
    ∀ b t n, Route g U S I b x t n → Before a t

/-- The candidate table I is read only on the seeds S in U. -/
def Exact (g : Panel V) (U S : Set V) (I T : V → Mark) : Prop :=
  ∀ x ∈ U, Wins g U S I x (T x)

def Measured (g : Panel V) (T : V → Mark) : Prop :=
  T g.root = ⟨0,3⟩ ∧ Exact g Set.univ {g.root} T T

def Consistent (g : Panel V) (T : V → Mark) : Prop :=
  ∀ x y, g.edge x y → Before (T y) (hop g y (T x))

def Need (g : Panel V) (U : Set V) (T : V → Mark) (x : V) : Prop :=
  ¬∃ y ∈ U, g.edge y x ∧ T x = hop g x (T y)

def Covers (g : Panel V) (U S : Set V) (T : V → Mark) : Prop :=
  ∀ x ∈ U, Need g U T x → x ∈ S

/-- The interface uses just serviced exits. The root's home record is public. -/
def Rim (g : Panel V) (U : Set V) : Set V :=
  {x | x ∈ U ∧ (x = g.root ∨ ∃ y, g.edge x y ∧ y ∉ U)}

theorem head {b x a n} (h : Route g U S I b x a n) :
    b ∈ U ∧ b ∈ S ∧ x ∈ U ∧ a.stamp = (I b).stamp+n := by
  induction h with
  | seed hx hs => exact ⟨hx,hs,hx,rfl⟩
  | next _ _ hy ih =>
    exact ⟨ih.1,ih.2.1,hy,congrArg Nat.succ ih.2.2.2⟩

theorem unique (h : Exact g U S I T) {x a} (hx : x ∈ U) (k : Wins g U S I x a) :
    a = T x := by
  obtain ⟨b,n,p⟩ := (h x hx).1
  obtain ⟨c,m,q⟩ := k.1
  exact (k.2 b _ n p).same ((h x hx).2 c _ m q)

/-- A shortest report on the full graph can be extended by a single edge. -/
theorem localBound (h : Measured g T) : Consistent g T := by
  intro x y xy
  obtain ⟨b,n,p⟩ := (h.2 x trivial).1
  exact (h.2 y trivial).2 b _ _ (p.next xy trivial)

/-- Necessity holds even with arbitrary labels at the allowed seeds. -/
theorem necessary (h : Exact g U S I T) : Covers g U S T := by
  intro x hx gap
  obtain ⟨b,n,p⟩ := (h x hx).1
  generalize saved : T x = val at p
  cases p with
  | seed _ hs => exact hs
  | @next y x a n q yx hx =>
    have hy := (head q).2.2.1
    obtain ⟨z,m,r⟩ := (h y hy).1
    have lower := (h x hx).2 z _ _ (r.next yx hx)
    have upper := keep (g:=g) x ((h y hy).2 _ _ _ q)
    rw [← saved] at upper
    exact (gap ⟨y,hy,yx,lower.same upper⟩).elim

theorem noShortcut (h : Consistent g T) (agree : ∀ z ∈ U, z ∈ S → I z = T z)
    {b x a n} (p : Route g U S I b x a n) : Before (T x) a := by
  induction p with
  | seed hx hs =>
    rw [agree _ hx hs]
    exact ⟨le_rfl,fun _ => le_rfl⟩
  | next _ yx _ ih => exact (h _ _ yx).trans (keep _ ih)

theorem attain (cover : Covers g U S T) (agree : ∀ z ∈ U, z ∈ S → I z = T z)
    (x : V) (hx : x ∈ U) : ∃ b n, Route g U S I b x (T x) n := by
  by_cases hs : x ∈ S
  · rw [← agree _ hx hs]
    exact ⟨x,0,.seed hx hs⟩
  have pred : ¬Need g U T x := fun gap => hs (cover x hx gap)
  obtain ⟨y,hy,yx,e⟩ := not_not.mp pred
  have decr : (T y).stamp < (T x).stamp := by
    rw [e]
    exact Nat.lt_succ_self _
  obtain ⟨b,n,r⟩ := attain cover agree y hy
  exact ⟨b,n+1,e.symm ▸ r.next yx hx⟩
termination_by (T x).stamp

theorem sufficient (h : Consistent g T) (cover : Covers g U S T)
    (agree : ∀ z ∈ U, z ∈ S → I z = T z) : Exact g U S I T := by
  intro x hx
  exact ⟨attain cover agree x hx,fun _ _ _ p => noShortcut h agree p⟩

theorem exact_iff (h : Consistent g T) :
    Exact g U S T T ↔ Covers g U S T :=
  ⟨necessary,fun cover => sufficient h cover (fun _ _ _ => rfl)⟩

theorem rimCovers (h : Measured g T) (sym : ∀ x y, g.edge x y → g.edge y x) :
    Covers g U (Rim g U) T := by
  intro x hx gap
  refine ⟨hx,?_⟩
  by_cases home : x=g.root
  · exact Or.inl home
  have p : ¬Need g Set.univ T x :=
    fun need => home (necessary h.2 x trivial need)
  obtain ⟨y,_,yx,e⟩ := not_not.mp p
  exact Or.inr ⟨y,sym y x yx,fun hy => gap ⟨y,hy,yx,e⟩⟩

theorem interface (h : Measured g T) (sym : ∀ x y, g.edge x y → g.edge y x)
    (agree : ∀ z ∈ U, z ∈ Rim g U → I z=T z) : Exact g U (Rim g U) I T :=
  sufficient (localBound h) (rimCovers h sym) agree

/-- An exit is essential for the complete label precisely when every inside
arrival with the exact stamp has a strictly larger receiver slot. -/
theorem strictSlot (h : Consistent g T) (x : V) :
    Need g U T x ↔ ∀ y ∈ U, g.edge y x → (T x).stamp = (T y).stamp+1 →
      (T x).slot < (hop g x (T y)).slot := by
  constructor
  · intro none y hy yx eq
    have same : (T x).stamp = (hop g x (T y)).stamp := eq
    have le := (h y x yx).2 same
    refine lt_of_le_of_ne le (fun e => none ⟨y,hy,yx,?_⟩)
    exact (h y x yx).same ⟨same.ge,fun _ => e.ge⟩
  · rintro strict ⟨y,hy,yx,e⟩
    exact (strict y hy yx (congrArg Mark.stamp e)).ne (congrArg Mark.slot e)

def mute (g : Panel V) : Panel V := {g with native := fun _ => 0}
def plain (T : V → Mark) (x : V) : Mark := ⟨(T x).stamp,0⟩
def Dip (g : Panel V) (U : Set V) (T : V → Mark) (x : V) : Prop :=
  ∀ y ∈ U, g.edge y x → (T x).stamp ≤ (T y).stamp

theorem muteBound (h : Consistent g T) : Consistent (mute g) (plain T) := by
  intro x y e
  refine ⟨(h x y e).1,fun _ => ?_⟩
  simp [plain,hop,mute]

theorem localMinimum (h : Consistent g T) (x : V) :
    Need (mute g) U (plain T) x ↔ Dip g U T x := by
  rw [strictSlot (muteBound h)]
  simp only [Dip,plain,hop,mute,ite_self]
  constructor
  · intro p y hy e
    have a : (T x).stamp ≤ (T y).stamp + 1 := (h y x e).1
    have b := p y hy e
    omega
  · intro p y hy e eq
    have b := p y hy e
    omega

theorem versions (h : Consistent g T) :
    Exact (mute g) U S (plain T) (plain T) ↔
    ∀ x ∈ U, Dip g U T x → x ∈ S := by
  rw [exact_iff (muteBound h)]
  simp only [Covers,localMinimum h]

theorem dipNeedsSlot {x} (h : Dip g U T x) : Need g U T x := by
  rintro ⟨y,hy,e,eq⟩
  have a := h y hy e
  have b : (T x).stamp = (T y).stamp+1 := congrArg Mark.stamp eq
  omega

/-- Restrict the result of one solve to the next interface. No other
measurements are required within the smaller domain. -/
theorem compose {W : Set V} {J : V → Mark} (h : Measured g T)
    (sym : ∀ x y, g.edge x y → g.edge y x) (sub : W ⊆ U)
    (first : Exact g U S I T) (read : ∀ x ∈ Rim g W, Wins g U S I x (J x)) :
    Exact g W (Rim g W) J T :=
  interface h sym (fun x hx b => unique first (sub hx) (read x b))

/-- The same comparisons at the interface give the same interior winners. -/
theorem common {T' : V → Mark} (h : Exact g U S I T) (h' : Exact g U S I T') :
    ∀ x ∈ U, T x = T' x :=
  fun x hx => unique h' hx (h x hx)

section Finite
variable [Fintype V]

noncomputable def free (U S : Set V) : Finset V := by
  classical
  exact Finset.univ.filter fun x => x ∈ U ∧ x ∉ S

noncomputable def budget (U S : Set V) (T : V → Mark) (x : V) : Finset V :=
  (free U S).filter fun y => (T y).stamp ≤ (T x).stamp

private theorem smaller {x y} (hx : x ∈ U) (hs : x ∉ S)
    (lt : (T y).stamp < (T x).stamp) :
    (budget U S T y).card < (budget U S T x).card := by
  apply Finset.card_lt_card
  constructor
  · intro z hz
    simp only [budget,Finset.mem_filter] at hz ⊢
    exact ⟨hz.1,hz.2.trans lt.le⟩
  · intro inc
    have a : x ∈ budget U S T x := by simp [budget,free,hx,hs]
    have b := inc a
    simp only [budget,Finset.mem_filter] at b
    exact lt.not_ge b.2

private theorem shortWitness (cover : Covers g U S T)
    (agree : ∀ z ∈ U, z ∈ S → I z = T z) (x : V) (hx : x ∈ U) :
    ∃ b n, Route g U S I b x (T x) n ∧ n ≤ (budget U S T x).card := by
  by_cases hs : x ∈ S
  · refine ⟨x,0,?_,Nat.zero_le _⟩
    rw [← agree _ hx hs]
    exact .seed hx hs
  have pred : ¬Need g U T x := fun gap => hs (cover x hx gap)
  obtain ⟨y,hy,yx,e⟩ := not_not.mp pred
  have lt : (T y).stamp < (T x).stamp := by
    rw [e]
    exact Nat.lt_succ_self _
  obtain ⟨b,n,r,bound⟩ := shortWitness cover agree y hy
  exact ⟨b,n+1,e.symm ▸ r.next yx hx, Nat.succ_le_of_lt (bound.trans_lt (smaller hx hs lt))⟩
termination_by (T x).stamp

/-- One stage uses at most the number of unseeded vertices, and at most
the recovered version. These are bounds on dependency length. -/
theorem stage (cover : Covers g U S T) (agree : ∀ z ∈ U, z ∈ S → I z = T z)
    (x : V) (hx : x ∈ U) :
    ∃ b n, Route g U S I b x (T x) n ∧ n ≤ min (free U S).card (T x).stamp := by
  obtain ⟨b,n,r,m⟩ := shortWitness cover agree x hx
  have k := (head r).2.2.2
  exact ⟨b,n,r,le_min (m.trans (Finset.card_filter_le _ _)) (by omega)⟩
end Finite

section Stability
variable {x b : V} {a : Mark} {n : ℕ} {ε : ℝ} {err : V → ℝ}

/-- Independent additive import errors are charged once per candidate.
The initial receiver identity and the discrete slot stay fixed. -/
def Best (g : Panel V) (U S : Set V) (I : V → Mark) (err : V → ℝ)
    (b x : V) (a : Mark) : Prop :=
  ∀ c m j, Route g U S I c x m j →
    (a.stamp : ℝ) + err b ≤ m.stamp + err c ∧
    ((a.stamp : ℝ) + err b = m.stamp + err c → a.slot ≤ m.slot)

/-- Continuation is nonexpansive. A sub-half-count perturbation never
selects a strictly longer route, at any depth. -/
theorem stable (h : Exact g U S I T) (r : Route g U S I b x a n)
    (bound : ∀ c ∈ S, |err c| ≤ ε) (best : Best g U S I err b x a) :
    |(a.stamp : ℝ) + err b - (T x).stamp| ≤ ε ∧
    (2 * ε < 1 → a.stamp = (T x).stamp) := by
  have hx := (head r).2.2.1
  obtain ⟨c,m,p⟩ := (h x hx).1
  have l : ((T x).stamp : ℝ) ≤ a.stamp :=
    Nat.cast_le.mpr ((h x hx).2 b _ _ r).1
  have lo := (abs_le.mp (bound b (head r).2.1)).1
  have hi := (abs_le.mp (bound c (head p).2.1)).2
  have upper := (best c _ _ p).1
  constructor
  · exact abs_le.mpr ⟨by linarith,by linarith⟩
  · intro small
    apply Nat.le_antisymm _ ((h x hx).2 b _ _ r).1
    by_contra failed
    have lt : (((T x).stamp+1 : ℕ) : ℝ) ≤ a.stamp := Nat.cast_le.mpr (Nat.lt_of_not_ge failed)
    rw [Nat.cast_add,Nat.cast_one] at lt
    linarith

/-- Every seed attaining the correct stamp can attain its lowest slot. -/
def Protected (g : Panel V) (U S : Set V) (I T : V → Mark) (x : V) : Prop :=
  ∀ b a n, Route g U S I b x a n → a.stamp = (T x).stamp →
    ∃ j, Route g U S I b x (T x) j

theorem stablePair (h : Exact g U S I T) (r : Route g U S I b x a n)
    (bound : ∀ c ∈ S, |err c| ≤ ε) (small : 2 * ε < 1)
    (safe : Protected g U S I T x) (best : Best g U S I err b x a) :
    a = T x := by
  have eq := (stable h r bound best).2 small
  obtain ⟨m,p⟩ := safe b a n r eq
  have hit : (a.stamp : ℝ) + err b = (T x).stamp + err b := by rw [eq]
  exact (Before.same ⟨eq.le,fun _ => (best b _ _ p).2 hit⟩
    ((h x (head r).2.2.1).2 b _ _ r))

/-- Failure of seed protection allows an arbitrarily small import shift
strictly below every candidate carrying the correct complete report. -/
theorem strictShift (unsafeTie : ¬Protected g U S I T x) (pos : 0 < ε) :
    ∃ e : V → ℝ, (∀ c, |e c| ≤ ε) ∧
    ∃ b a n, Route g U S I b x a n ∧ a.stamp = (T x).stamp ∧
    ∀ c m, Route g U S I c x (T x) m →
      (a.stamp : ℝ) + e b < (T x).stamp + e c := by
  classical
  unfold Protected at unsafeTie
  push Not at unsafeTie
  obtain ⟨b,a,n,r,eq,no⟩ := unsafeTie
  refine ⟨fun c => if c=b then -ε else 0,?_,b,a,n,r,eq,?_⟩
  · intro c
    by_cases hc : c=b <;> simp [hc,abs_of_pos pos,pos.le]
  · intro c m p
    have diff : c ≠ b := by
      rintro rfl
      exact no m p
    simp [eq,diff,pos]

end Stability

/-- A route survives expansion of the retained domain when its starting
report is preserved. -/
theorem extend {J : V → Mark} {W : Set V} {b x a n}
    (p : Route g U S I b x a n) (sub : U ⊆ W)
    (agree : ∀ z ∈ U, z ∈ S → I z = J z) : Route g W S J b x a n := by
  induction p with
  | seed hx hs =>
    rw [agree _ hx hs]
    exact .seed (sub hx) hs
  | next _ yx hy ih => exact ih.next yx (sub hy)

/-- With only the home report, an induced domain gets the exact pair iff
one global winner fits inside it. Other shortest paths may leave it. -/
theorem collar (h : Measured g T) {x : V} :
    Wins g U {g.root} T x (T x) ↔ ∃ n, Route g U {g.root} T g.root x (T x) n := by
  constructor
  · intro w
    obtain ⟨b,n,p⟩ := w.1
    have e : b=g.root := (head p).2.1
    exact ⟨n,e ▸ p⟩
  · rintro ⟨n,p⟩
    exact ⟨⟨_,_,p⟩,fun _ _ _ q => noShortcut (localBound h) (fun _ _ _ => rfl) q⟩

theorem wider (h : Measured g T) {W : Set V} {x : V} (sub : U ⊆ W)
    (good : Wins g U {g.root} T x (T x)) : Wins g W {g.root} T x (T x) := by
  obtain ⟨n,p⟩ := (collar h).mp good
  exact (collar h).mpr ⟨n,extend p sub (fun _ _ _ => rfl)⟩

/-- Labels away from the seed set are never queried in a solve. -/
theorem sameInput {T' : V → Mark} (a : Exact g U S T T)
    (b : Exact g U S T' T') (same : ∀ z ∈ U, z ∈ S → T z=T' z)
    (x : V) (hx : x ∈ U) : T x = T' x := by
  obtain ⟨i,n,p⟩ := (a x hx).1
  obtain ⟨j,m,q⟩ := (b x hx).1
  exact Before.same ((a x hx).2 j _ m (extend q (Set.Subset.rfl) (fun z u s => (same z u s).symm)))
    ((b x hx).2 i _ n (extend p (Set.Subset.rfl) same))

/-- Count distinguishable completed tables for a fixed internal reader.
The location of K, the receiver and the retained connections are fixed.
Only K's labels are varied. -/
theorem capacity {A : Type*} [Fintype A] (K : Finset V) (L : ℕ) (data : A → V → Mark)
    (solve : ∀ i, Exact g U (insert g.root (K : Set V)) (data i) (data i))
    (home : ∀ i, data i g.root = ⟨0,3⟩)
    (bounded : ∀ i x, x ∈ K → 1 ≤ (data i x).stamp ∧
      (data i x).stamp ≤ L ∧ (data i x).slot < 3)
    (distinct : ∀ i j, (∀ x ∈ U, data i x = data j x) → i=j) :
    Fintype.card A ≤ (L*3)^K.card := by
  classical
  let encode : A → (↥K → Fin L × Fin 3) := fun i x =>
    ⟨⟨(data i x).stamp-1,by
       have m := bounded i x x.property
       omega⟩,⟨(data i x).slot,(bounded i x x.property).2.2⟩⟩
  have inj : Function.Injective encode := by
    intro i j eq
    apply distinct
    apply sameInput (solve i) (solve j)
    intro x _ hx
    rcases hx with hx | hx
    · subst x
      rw [home,home]
    · have r := congrFun eq (⟨x,hx⟩ : ↥K)
      have u : (data i x).stamp-1 = (data j x).stamp-1 :=
        congrArg (fun z : Fin L × Fin 3 => z.1.val) r
      have v : (data i x).slot = (data j x).slot :=
        congrArg (fun z : Fin L × Fin 3 => z.2.val) r
      have p := (bounded i x hx).1
      have q := (bounded j x hx).1
      exact Before.same ⟨by omega, fun _ => v.le⟩ ⟨by omega, fun _ => v.ge⟩
  simpa only [Fintype.card_fun,Fintype.card_prod,Fintype.card_coe,Fintype.card_fin]
    using Fintype.card_le_of_injective encode inj

section Prefix

/-- A solve with just the marked home. The seed set is the receiver singleton. -/
def start (_ : V) : Mark := ⟨0,3⟩

/-- No service leaving the reporting set can be taken in k or fewer steps.
This test uses only retained walks from the receiver and flags at their ends. -/
def Clear (g : Panel V) (U : Set V) (k : ℕ) : Prop :=
  ∀ b x a n, Route g U {g.root} start b x a n → n < k →
    ∀ y, g.edge x y → y ∈ U

variable {k : ℕ}

theorem confined (home : g.root ∈ U) (clear : Clear g U k)
    {b x a n} (p : Route g Set.univ {g.root} start b x a n) (le : n ≤ k) :
    Route g U {g.root} start b x a n := by
  induction p with
  | seed _ seed =>
    have e : b = g.root := seed
    exact .seed (e.symm ▸ home) seed
  | next _ edge _ ih =>
    have q := ih (Nat.le_of_succ_le le)
    exact q.next edge (clear _ _ _ _ q le _ edge)

/-- Below the first outside contact, both membership and the winning label
are recovered. The local reader receives no target list or exterior labels. -/
theorem exactPrefix (h : Measured g T) (home : g.root ∈ U) (clear : Clear g U k)
    (x : V) (a : Mark) :
    (a.stamp ≤ k ∧ Wins g U {g.root} start x a) ↔
      ((T x).stamp ≤ k ∧ a = T x) := by
  have full : Exact g Set.univ {g.root} start T :=
    sufficient (localBound h) (necessary h.2) (by
      intro z _ hz
      rw [show z=g.root from hz]
      exact h.1.symm)
  have inside (low : (T x).stamp ≤ k) : Wins g U {g.root} start x (T x) := by
    obtain ⟨b,n,r⟩ := (full x trivial).1
    have len : (T x).stamp = n := by simpa [start] using (head r).2.2.2
    exact ⟨⟨b,n,confined home clear r (len ▸ low)⟩,
      fun _ _ _ p => (full x trivial).2 _ _ _ (extend p (Set.subset_univ U) (fun _ _ _ => rfl))⟩
  constructor
  · rintro ⟨le,w⟩
    obtain ⟨b,n,r⟩ := w.1
    have ge := (full x trivial).2 _ _ _ (extend r (Set.subset_univ U) (fun _ _ _ => rfl))
    have low := ge.1.trans le
    obtain ⟨c,m,p⟩ := (inside low).1
    exact ⟨low, (w.2 c _ m p).same ge⟩
  · rintro ⟨low,rfl⟩
    exact ⟨low,inside low⟩

/-- The first possible outside contact is exactly the first version
with a missing origin, even if that origin's name is not exposed. -/
theorem clear_iff (h : Measured g T) (home : g.root ∈ U) :
    Clear g U k ↔ ∀ x, (T x).stamp ≤ k → x ∈ U := by
  constructor
  · intro clear x low
    obtain ⟨b,n,r⟩ := ((exactPrefix h home clear x _).mpr ⟨low,rfl⟩).2.1
    exact (head r).2.2.1
  · intro all b x a n p lt y xy
    apply all y
    have r := extend (J:=T) p (Set.subset_univ U) (by
      intro z _ hz
      rw [show z=g.root from hz]
      exact h.1.symm)
    have len : a.stamp = n := by simpa [start] using (head p).2.2.2
    have ge : (T y).stamp ≤ a.stamp+1 := (h.2 y trivial).2 _ _ _ (r.next xy trivial) |>.1
    omega

/-- C's contact ball contains every prefix of every B route up to the
indicated version. Only the service relation is shared between receivers. -/
theorem crossBall {c : Panel V} {L : ℕ} (h : Measured c T)
    (same : ∀ x y, g.edge x y → c.edge x y)
    (room : (T g.root).stamp + k ≤ L) :
    g.root ∈ {x | (T x).stamp ≤ L} ∧ Clear g {x | (T x).stamp ≤ L} k := by
  refine ⟨show (T g.root).stamp ≤ L by omega,?_⟩
  intro b x a n p lt y xy
  have step {i j} (e : g.edge i j) : (T j).stamp ≤ (T i).stamp + 1 :=
    (localBound h i j (same i j e)).1
  have dist : (T x).stamp ≤ (T g.root).stamp + n := by
    clear lt y xy
    induction p with
    | seed _ seed =>
      rw [show b=g.root from seed]
      exact le_rfl
    | next _ e _ ih => exact (step e).trans (Nat.succ_le_succ ih)
  change (T y).stamp ≤ L
  have last := step xy
  omega

end Prefix

assert_no_sorry confined
assert_no_sorry exactPrefix
assert_no_sorry clear_iff
assert_no_sorry crossBall

section Identification

variable {W A P : Type*}

/-- A leading depth-h comparison and the ordered peer comparisons. -/
def word (L : V → A) (link : V → P → Option V) (x : V) : A × (P → Option A) :=
  (L x,fun s => (link x s).map L)

/-- The unordered extended comparisons prescribe a unique relabeling
of the ordered contacts when the leading comparisons distinguish all homes. -/
theorem identify {L : V → A} {R : W → A}
    {link : V → P → Option V} {other : W → P → Option W}
    (hL : Function.Injective L) (hR : Function.Injective R)
    (shared : ∀ z, (∃ x, word L link x = z) ↔ ∃ y, word R other y = z) :
    ∃! e : V ≃ W, (∀ x, R (e x) = L x) ∧
      (∀ x s, (link x s).map e = other (e x) s) := by
  have find (x : V) : ∃ y, word R other y = word L link x :=
    (shared _).mp ⟨x,rfl⟩
  let f := fun x => (find x).choose
  have full (x : V) : word R other (f x) = word L link x := (find x).choose_spec
  have name (x : V) : R (f x) = L x := congrArg Prod.fst (full x)
  have inj : Function.Injective f := by
    intro x y eq
    exact hL ((name x).symm.trans ((congrArg R eq).trans (name y)))
  have surj : Function.Surjective f := by
    intro y
    obtain ⟨x,h⟩ := (shared _).mpr ⟨y,rfl⟩
    exact ⟨x,hR ((name x).trans (congrArg Prod.fst h))⟩
  let e := Equiv.ofBijective f ⟨inj,surj⟩
  refine ⟨e,⟨name,?_⟩,?_⟩
  · intro x s
    apply Option.map_injective hR
    have agree : R ∘ e = L := funext name
    rw [Option.map_map,agree]
    exact (congrFun (congrArg Prod.snd (full x)) s).symm
  · intro e' he
    exact Equiv.ext fun x => hR ((he.1 x).trans (name x).symm)

end Identification

assert_no_sorry identify
assert_no_sorry exact_iff
assert_no_sorry interface
assert_no_sorry strictSlot
assert_no_sorry versions
assert_no_sorry compose
assert_no_sorry common
assert_no_sorry stage
assert_no_sorry stable
assert_no_sorry stablePair
assert_no_sorry strictShift
assert_no_sorry wider
assert_no_sorry capacity
end ReciprocalSeamV5.Interface
