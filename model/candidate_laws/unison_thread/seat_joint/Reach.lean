import Mathlib.Data.Finset.Card
import Mathlib.Logic.Equiv.Basic
import Mathlib.Util.AssertNoSorry

/-!
Reach of a single changed terminal phase under the Thread hand rule.

Start immediately after the changed operation, before the next read.
Its two endpoints are the only possible changes of hand. Hold fixed
all subsequent load comparisons, links, other phases, read masks,
and random numbers used to read the signs. Each common step carries
each hand to one destination and applies a local map there. The map
can include any composition of free turns, port pulses and link actions.
Each common sharp read prepares the same new hand in both histories
regardless of the sign obtained.

Use an identity permutation on delivery steps. Each seal is a read at
its own home and each halted home has the identity local map. The list
includes all such steps. The bound counts distinct origin readings,
including private seals. Copies, hashes and other meter readings are
outside this question. A changed load or a phase that changes the links
would require a new check of the common-step hypothesis.
-/

namespace Thread.Reach

structure Step (Site Hand Value : Type) where
  source : Site ≃ Site
  turn : Site → Hand → Hand
  ask : Finset Site
  observe : Site → Hand → Value
  reset : Site → Hand

variable {Site Hand Value : Type} [DecidableEq Site]

def agreeOff (s : Finset Site) (x y : Site → Hand) : Prop :=
  ∀ i, i ∉ s → x i = y i

namespace Step

variable (p : Step Site Hand Value)

def before (x : Site → Hand) (i : Site) := p.turn i (x (p.source i))

def after (x : Site → Hand) (i : Site) :=
  if i ∈ p.ask then p.reset i else p.before x i

def moved (s : Finset Site) := s.image p.source.symm

def live (s : Finset Site) := p.moved s \ p.ask

def exposed (s : Finset Site) := p.moved s ∩ p.ask

def changed [DecidableEq Value] (x y : Site → Hand) :=
  p.ask.filter fun i => p.observe i (p.before x i) ≠ p.observe i (p.before y i)

theorem transported {s : Finset Site} {x y : Site → Hand} (h : agreeOff s x y) :
    agreeOff (p.moved s) (p.before x) (p.before y) := by
  intro i hi
  have away : p.source i ∉ s := by
    intro inside
    exact hi (Finset.mem_image.mpr ⟨p.source i, inside, p.source.symm_apply_apply i⟩)
  exact congrArg (p.turn i) (h _ away)

theorem cleared {s : Finset Site} {x y : Site → Hand} (h : agreeOff s x y) :
    agreeOff (p.live s) (p.after x) (p.after y) := by
  intro i hi
  by_cases a : i ∈ p.ask
  · simp [after, a]
  · have away : i ∉ p.moved s := fun g => hi (Finset.mem_sdiff.mpr ⟨g,a⟩)
    simp only [after, if_neg a]
    exact p.transported h i away

theorem firstRead [DecidableEq Value] {s : Finset Site} {x y : Site → Hand}
    (h : agreeOff s x y) : p.changed x y ⊆ p.exposed s := by
  intro i hi
  obtain ⟨ask, ne⟩ := Finset.mem_filter.mp hi
  refine Finset.mem_inter.mpr ⟨?_, ask⟩
  by_contra away
  exact ne (congrArg (p.observe i) (p.transported h i away))

theorem stepCount (s : Finset Site) :
    (p.exposed s).card + (p.live s).card = s.card := by
  unfold exposed live
  rw [Finset.card_inter_add_card_sdiff]
  exact Finset.card_image_of_injective s p.source.symm.injective

end Step

/-- Count possible exposures separately at each write, even if the
same home receives two different affected hands at different times. -/
def opportunities : List (Step Site Hand Value) → Finset Site → ℕ
  | [], _ => 0
  | p :: t, s => (p.exposed s).card + opportunities t (p.live s)

def remaining : List (Step Site Hand Value) → Finset Site → Finset Site
  | [], s => s
  | p :: t, s => remaining t (p.live s)

def changes [DecidableEq Value] :
    List (Step Site Hand Value) → (Site → Hand) → (Site → Hand) → ℕ
  | [], _, _ => 0
  | p :: t, x, y => (p.changed x y).card + changes t (p.after x) (p.after y)

theorem accounting (t : List (Step Site Hand Value)) (s : Finset Site) :
    opportunities t s + (remaining t s).card = s.card := by
  induction t generalizing s with
  | nil => simp [opportunities, remaining]
  | cons p t ih =>
    rw [opportunities, remaining, Nat.add_assoc, ih, p.stepCount]

theorem bounded [DecidableEq Value] (t : List (Step Site Hand Value))
    {s : Finset Site} {x y : Site → Hand} (h : agreeOff s x y) :
    changes t x y ≤ opportunities t s := by
  induction t generalizing s x y with
  | nil => exact Nat.le_refl _
  | cons p t ih =>
    rw [changes, opportunities]
    exact Nat.add_le_add (Finset.card_le_card (p.firstRead h)) (ih (p.cleared h))

/-- A common permutation may keep a difference alive. Once read,
the same difference cannot contribute to any later reading. -/
theorem terminalPair [DecidableEq Value] (t : List (Step Site Hand Value))
    (a b : Site) {x y : Site → Hand} (outside : ∀ i, i ≠ a → i ≠ b → x i = y i) :
    changes t x y ≤ 2 := by
  have h : agreeOff {a,b} x y := by
    intro i hi
    exact outside i (fun eq => hi (by simp [eq])) (fun eq => hi (by simp [eq]))
  calc
    changes t x y ≤ opportunities t {a,b} := bounded t h
    _ ≤ opportunities t {a,b} + (remaining t {a,b}).card := Nat.le_add_right _ _
    _ = ({a,b} : Finset Site).card := accounting t _
    _ ≤ 2 := Finset.card_le_two

theorem append (t u : List (Step Site Hand Value)) (s : Finset Site) :
    remaining (t ++ u) s = remaining u (remaining t s) := by
  induction t generalizing s with
  | nil => rfl
  | cons p t ih => exact ih (p.live s)

/-- During delivery each still-live hand stays at its home. -/
theorem delivery (t : List (Step Site Hand Value)) (s : Finset Site)
    (fixed : ∀ p ∈ t, ∀ i, p.source i = i) (i : Site) :
    i ∈ remaining t s ↔ i ∈ s ∧ ∀ p ∈ t, i ∉ p.ask := by
  induction t generalizing s with
  | nil => simp [remaining]
  | cons p t ih =>
    have stay : p.source.symm = Equiv.refl Site := by
      ext j
      exact p.source.injective ((p.source.apply_symm_apply j).trans
        (fixed p (by simp) j).symm)
    have rest : ∀ r ∈ t, ∀ j, r.source j = j :=
      fun r hr => fixed r (List.mem_cons_of_mem p hr)
    rw [remaining, ih (p.live s) rest]
    simp [Step.live, Step.moved, stay, and_assoc]

/-- If every home seals, every original position contributes one
possible distinguishing read, even if its actual sign agrees. -/
theorem sealed (active seals : List (Step Site Hand Value)) (s : Finset Site)
    (fixed : ∀ p ∈ seals, ∀ i, p.source i = i)
    (cover : ∀ i, ∃ p ∈ seals, i ∈ p.ask) :
    opportunities (active ++ seals) s = s.card := by
  have empty : remaining (active ++ seals) s = ∅ := by
    rw [append]
    apply Finset.eq_empty_of_forall_notMem
    intro i hi
    obtain ⟨p,hp,ask⟩ := cover i
    exact ((delivery seals _ fixed i).mp hi).2 p hp ask
  simpa [empty] using accounting (active ++ seals) s

assert_no_sorry Step.transported
assert_no_sorry Step.cleared
assert_no_sorry Step.firstRead
assert_no_sorry Step.stepCount
assert_no_sorry accounting
assert_no_sorry bounded
assert_no_sorry terminalPair
assert_no_sorry append
assert_no_sorry delivery
assert_no_sorry sealed

end Thread.Reach
