import Mathlib.Data.Nat.Basic
import Mathlib.Util.AssertNoSorry

/-! Recognition with reciprocal slots.
A message at a slot identifies the peer only through what that peer has
already reported. There is no origin identifier in the relation. -/
namespace ReciprocalSeamV5.ReturnSlot
variable {Home Slot : Type*}

structure Panel (Home Slot : Type*) where
  peer : Home → Slot → Option Home
  back : Home → Slot → Slot
  reciprocal : ∀ x s y, peer x s = some y → peer y (back x s) = some x

/-- Same visible comparison at depth zero, then compare ordered peer reports. -/
def matchAt (g : Panel Home Slot) (base : Home → Home → Prop) :
    ℕ → Home → Home → Prop
  | 0 => base
  | n+1 => fun x z => matchAt g base n x z ∧
      ∀ s y, g.peer x s = some y →
         ∃ w, g.peer z s = some w ∧ g.back x s = g.back z s ∧ matchAt g base n y w

/-- One identified peer and the slot back to this observer suffice. -/
theorem step {g : Panel Home Slot} {base : Home → Home → Prop}
    {n : ℕ} {x y z : Home} {s : Slot} (link : g.peer x s = some y)
    (known : ∀ w, matchAt g base n y w → y=w)
    (same : matchAt g base (n+1) x z) : x=z := by
  obtain ⟨w,left,ret,eq⟩ := same.2 s y link
  obtain rfl := known w eq
  have a := g.reciprocal x s y link
  rw [ret,g.reciprocal z s y left] at a
  exact (Option.some.inj a).symm

theorem siblings {g : Panel Home Slot} {x y z : Home} {s t : Slot}
    (a : g.peer x s = some y) (b : g.peer z t = some y) (h : x≠z) :
    g.back x s ≠ g.back z t := by
  intro e
  have k := g.reciprocal x s y a
  rw [e,g.reciprocal z t y b] at k
  exact h (Option.some.inj k).symm

assert_no_sorry step
assert_no_sorry siblings
end ReciprocalSeamV5.ReturnSlot
