import Init

/-!
The spoke rule at a three-way junction.
The input to this argument is a pair of involutions whose two orders
differ by a central action. The link certificate establishes this
hypothesis for the charged port paths separately.
-/
namespace ReciprocalSeam.PortCrossings

inductive Spoke where
  | left | middle | right

variable {α : Type} (a b z : α → α)

def register (m r : Bool) (x : α) : α :=
  (if m then a else id) ((if r then b else id) x)

def erase (m r : Bool) (x : α) : α :=
  (if r then b else id) ((if m then a else id) x)

def step (s : Spoke) (m r : Bool) (x : α) : α :=
  match s with
  | .left => erase a b m r (register a b m r x)
  | .middle => erase a b (!m) r (register a b m r (a x))
  | .right => erase a b m (!r) (register a b m r (b x))

/-- The append and reorder operation leaves a central action only at the middle
spoke with the last one occupied. The left spoke has the identity gate. -/
theorem crossing (aa : ∀ x, a (a x) = x) (bb : ∀ x, b (b x) = x)
    (ba : ∀ x, b (a x) = z (a (b x)))
    (az : ∀ x, a (z x) = z (a x)) (bz : ∀ x, b (z x) = z (b x))
    (s : Spoke) (m r : Bool) (x : α) :
    step a b s m r x = (match s with
      | .middle => if r then z x else x
      | _ => x) := by
  cases s <;> cases m <;> cases r <;>
    simp [step, register, erase, aa, bb, ba, az, bz]

/-- A meter that stores the total tip count forgets either permutation. -/
theorem reset (x y : Nat) (hx : x ≤ 1) (hy : y ≤ 1) :
    x + y - (y+x) = 0 ∧ x+y + (1-y) + (1-x) = 2 := by omega

end ReciprocalSeam.PortCrossings
