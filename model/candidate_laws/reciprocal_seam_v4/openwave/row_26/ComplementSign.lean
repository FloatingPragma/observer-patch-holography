import Mathlib.Data.Complex.Basic
import Mathlib.Data.List.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Six neutral sites. Kernels below are evaluated on the three-upper sector.
The label result concerns selective sharp readings, with only neutral turns
before the first. The last test instead reads the three commuting swap signs. -/

namespace ReciprocalSeam.ComplementSign
open Complex
noncomputable section

abbrev Word := Bool × Bool × Bool × Bool × Bool × Bool
abbrev Kernel := Word → Word → ℂ

def flip (x : Word) : Word :=
  let (a,b,c,d,e,f) := x
  (!a,!b,!c,!d,!e,!f)

def slot (j : Fin 6) (x : Word) : Bool :=
  let (a,b,c,d,e,f) := x
  match j with
  | 0 => a
  | 1 => b
  | 2 => c
  | 3 => d
  | 4 => e
  | 5 => f

theorem flip_slot (j : Fin 6) (x : Word) : slot j (flip x) = !(slot j x) := by
  match j with
  | 0 | 1 | 2 | 3 | 4 | 5 => rfl

/-- Includes each neighbouring exchange. -/
theorem commute (s : Word → Word) (p : Fin 6 → Fin 6)
    (hp : ∀ j x, slot j (s x) = slot (p j) x) (x : Word) :
    s (flip x) = flip (s x) := by
  have h (j : Fin 6) : slot j (s (flip x)) = slot j (flip (s x)) := by
    rw [hp, flip_slot, flip_slot, hp]
  exact Prod.ext (h 0) (Prod.ext (h 1) (Prod.ext (h 2)
    (Prod.ext (h 3) (Prod.ext (h 4) (h 5)))))

/-- (Id + t R)/20, physically used for |t| ≤ 1. -/
def rho (t : ℝ) : Kernel := fun x y =>
  ((if x = y then 1 else 0) + (if flip x = y then (t : ℂ) else 0)) / 20

/-- Conjugation by ((1−i)Id + (1+i)s)/2 for an involutive exchange. -/
def turn (s : Word → Word) (k : Kernel) : Kernel := fun x y =>
  (k x y + k (s x) (s y) + I * (k (s x) y - k x (s y))) / 2

theorem steady (t : ℝ) (s : Word → Word) (inv : Function.Involutive s)
    (comm : ∀ x, s (flip x) = flip (s x)) : turn s (rho t) = rho t := by
  have same (x y : Word) : rho t (s x) (s y) = rho t x y := by
    simp only [rho, ← comm, inv.injective.eq_iff]
  funext x y
  have h : rho t (s x) y = rho t x (s y) := by
    simpa only [inv y] using same x (s y)
  unfold turn
  rw [same, h]
  ring

def read (j : Fin 6) (b : Bool) (k : Kernel) : Kernel := fun x y =>
  if slot j x = b ∧ slot j y = b then k x y else 0

theorem blind (j : Fin 6) (b : Bool) (t : ℝ) :
    read j b (rho t) = read j b (rho 0) := by
  funext x y
  unfold read
  split
  · next h =>
      have ne : flip x ≠ y := by
        rintro rfl
        have bad := h.2
        rw [flip_slot, h.1] at bad
        cases b <;> contradiction
      simp [rho, ne]
  · rfl

theorem unread (j : Fin 6) (t : ℝ) :
    read j false (rho t) + read j true (rho t) =
      read j false (rho 0) + read j true (rho 0) := by
  rw [blind j false t, blind j true t]

/-- Every permutation leaving any one slot untouched, e.g. any proper
subproduct of the three signs, misses the contrast even term by term. -/
theorem untouched (j : Fin 6) (s : Word → Word) (fixed : ∀ x, slot j (s x) = slot j x)
    (t : ℝ) (x : Word) : rho t x (s x) = rho 0 x (s x) := by
  have ne : flip x ≠ s x := by
    intro eq
    have bad := fixed x
    rw [← eq, flip_slot] at bad
    cases slot j x <;> simp_all
  simp [rho, ne]

/-- Arbitrary neutral prefix and arbitrary continuation on this outcome.
Kernels are unnormalized so this also retains the branch probability. -/
theorem history {α : Type*} (j : Fin 6) (b : Bool) (t : ℝ)
    (before : List (Word → Word))
    (ok : ∀ s ∈ before, Function.Involutive s ∧ ∀ x, s (flip x) = flip (s x))
    (after : Kernel → α) :
    after (read j b (before.foldr turn (rho t))) =
      after (read j b (before.foldr turn (rho 0))) := by
  have stable (u : ℝ) : before.foldr turn (rho u) = rho u := by
    induction before with
    | nil => rfl
    | cons s rest ih =>
      obtain ⟨i,c⟩ := ok s (by simp)
      rw [List.foldr_cons, ih (fun a ha => ok a (List.mem_cons_of_mem _ ha)), steady u s i c]
  rw [stable, stable, blind]

private def bits : List Bool := [false, true]
def words : List Word := do
  let a ← bits
  let b ← bits
  let c ← bits
  let d ← bits
  let e ← bits
  let f ← bits
  if [a,b,c,d,e,f].count true = 3 then return (a,b,c,d,e,f) else []

def matching (l m r : Bool) (x : Word) : Word :=
  let (a,b,c,d,e,f) := x
  (if l then b else a, if l then a else b, if m then d else c,
    if m then c else d, if r then f else e, if r then e else f)

set_option maxRecDepth 4000 in
theorem counts : words.length = 20 ∧ words.Nodup ∧
    (words.filter fun x => x == matching true true true x).length = 0 ∧
    (words.filter fun x => flip x == matching true true true x).length = 8 := by
  decide

private theorem indicator (f g : Word → Word) (xs : List Word) (c : ℂ) :
    (xs.map fun x => if f x = g x then c else 0).sum =
      ((xs.filter fun x => f x == g x).length : ℂ) * c := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    rw [List.map_cons, List.sum_cons, ih, List.filter_cons]
    by_cases h : f a = g a <;> simp [h]
    ring

/-- Trace against the product of signs on 12,34,56. -/
theorem signed (t : ℝ) :
    (words.map fun x => rho t x (matching true true true x)).sum = 2 * (t : ℂ) / 5 := by
  let s := matching true true true
  have expand (xs : List Word) :
      (xs.map fun x => rho t x (s x)).sum =
        ((xs.map fun x => if x = s x then (1 : ℂ) else 0).sum +
        (xs.map fun x => if flip x = s x then (t : ℂ) else 0).sum) / 20 := by
    induction xs with
    | nil => simp
    | cons x xs ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      unfold rho
      ring
  rw [expand, indicator (fun x => x) s, indicator flip s]
  change ((↑(words.filter fun x => x == matching true true true x).length : ℂ) * 1 +
    (↑(words.filter fun x => flip x == matching true true true x).length : ℂ) * t) / 20 = _
  rw [counts.2.2.1, counts.2.2.2]
  push_cast
  ring

assert_no_sorry commute
assert_no_sorry steady
assert_no_sorry blind
assert_no_sorry unread
assert_no_sorry untouched
assert_no_sorry history
assert_no_sorry counts
assert_no_sorry signed
#print axioms signed

end
end ReciprocalSeam.ComplementSign
