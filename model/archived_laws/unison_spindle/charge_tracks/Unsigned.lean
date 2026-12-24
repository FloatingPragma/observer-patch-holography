import Std

/-! The load part of the Spindle and Loom contact rule.
    This reader sees occupancy, changes and eligibility to continue.
    It has no access to the signed load, winner or electric level. -/
namespace Spindle.Unsigned

abbrev Load := Fin 3
abbrev Ledger := Nat → Load

def opposite (x : Load) : Load := ⟨2 - x.val, by omega⟩

def occupied (x : Load) : Bool := x != 1

/-- A true comparison sends any spare to the first home. -/
def split (x y : Load) (bit : Bool) : Load × Load :=
  let n := x.val + y.val
  let a := n / 2 + (if bit then n % 2 else 0)
  (⟨a, by dsimp [a, n]; split <;> omega⟩, ⟨n - a, by dsimp [a, n]; split <;> omega⟩)

theorem mirror : ∀ (x y : Load) (b : Bool),
    split (opposite x) (opposite y) (!b) =
      let (u, v) := split x y b
      (opposite u, opposite v) := by decide

/-- With one occupied end the value stays or crosses. With two,
    both values stay exactly when equal. -/
theorem follow : ∀ (x y : Load) (b : Bool),
    let (u, v) := split x y b
    if occupied x && occupied y then
      if x = y then u = x ∧ v = y else u = 1 ∧ v = 1
    else (u = x ∧ v = y) ∨ (u = y ∧ v = x) := by decide

theorem flip : ∀ x : Load, occupied (opposite x) = occupied x := by decide
theorem different : ∀ x : Load, occupied x → opposite x ≠ x := by decide
theorem twice : ∀ x : Load, opposite (opposite x) = x := by decide

structure Visit where
  left : Nat
  right : Nat
  distinct : left ≠ right
  bit : Bool

def Visit.reverseBit (e : Visit) : Visit := { e with bit := !e.bit }

def next (s : Ledger) (e : Visit) : Ledger :=
  let (x, y) := split (s e.left) (s e.right) e.bit
  fun i => if i = e.left then x else if i = e.right then y else s i

theorem step (s : Ledger) (e : Visit) :
    next (opposite ∘ s) e.reverseBit = opposite ∘ next s e := by
  funext i
  simp only [next, Function.comp_apply, Visit.reverseBit, mirror]
  cases split (s e.left) (s e.right) e.bit
  simp only
  split
  · rfl
  · split <;> rfl

structure View where
  bits : Nat → Bool
  change : Nat → Bool
  active : Bool

def active (homes : List Nat) (s : Ledger) : Bool :=
  homes.any (fun i => s i == 0) && homes.any (fun i => s i == 2)

def view (homes : List Nat) (s t : Ledger) : View :=
  ⟨occupied ∘ t, fun i => s i != t i, active homes t⟩

theorem same (homes : List Nat) (s t : Ledger) :
    view homes (opposite ∘ s) (opposite ∘ t) = view homes s t := by
  have act : active homes (opposite ∘ t) = active homes t := by
    have low : ∀ x : Load, (opposite x == 0) = (x == 2) := by decide
    have high : ∀ x : Load, (opposite x == 2) = (x == 0) := by decide
    simp only [active, Function.comp_apply, low, high, Bool.and_comm]
  have change : ∀ x y : Load, (opposite x != opposite y) = (x != y) := by decide
  unfold view
  rw [act]
  simp only [Function.comp_def, flip, change]

def trace (homes : List Nat) (s : Ledger) : List Visit → List View
  | [] => []
  | e :: es => view homes s (next s e) :: trace homes (next s e) es

/-- Every intermediate unsigned map, every changed holding and
    every check of the stopping condition agree. -/
theorem indistinguishable (homes : List Nat) (s : Ledger) (es : List Visit) :
    trace homes (opposite ∘ s) (es.map Visit.reverseBit) = trace homes s es := by
  induction es generalizing s with
  | nil => rfl
  | cons e es ih =>
    simp only [List.map_cons, trace, step, same, ih]

theorem no_reader (homes : List Nat) (s : Ledger) (i : Nat)
    (charged : occupied (s i)) (es : List Visit) (read : List View → Load) :
    ¬ (read (trace homes s es) = s i ∧
       read (trace homes (opposite ∘ s) (es.map Visit.reverseBit)) = opposite (s i)) := by
  rw [indistinguishable]
  exact fun h => different (s i) charged (h.2.symm.trans h.1)

end Spindle.Unsigned
