import Std

/-!
A finite obstruction to early consent. Orient the two discrepancies so
the scarcer one has value +1. Singles have value 0. Mark the descendants
of selected positive loads forward (red) and all ancestors of those
final red sites backward (blue). A marked input at a gate makes both
outputs red. Both blue inputs are the union of the blue outputs.
-/
namespace Loom.JointConsent

def weight (red blue : Bool) (x : Int) : Int :=
  (if red then max x 0 else 0) - (if blue then max (-x) 0 else 0)

/-- If a marked input arrives, both outputs belong to the final cone.
Otherwise the repair cannot increase the total of the negative parts. -/
theorem gate (r s u v : Bool) (x y z w : Int)
    (conserve : x + y = z + w)
    (equalize : z ≤ w + 1 ∧ w ≤ z + 1)
    (nest : (r || s) = true → u = true ∧ v = true) :
    weight r (u || v) x + weight s (u || v) y ≤
    weight (r || s) u z + weight (r || s) v w := by
  cases r <;> cases s <;> cases u <;> cases v <;>
    simp_all [weight] <;> omega

/-- A more general marking may lose at most a specified integer at a
contact. The executable checks this inequality on every legal pair
of inputs and outputs. The forward and backward marking above costs zero. -/
def Cost (p q r s : Int → Int) (loss : Int) : Prop :=
  ∀ x y z w : Int,
    (-1 ≤ x ∧ x ≤ 1) → (-1 ≤ y ∧ y ≤ 1) →
    x + y = z + w → (z ≤ w + 1 ∧ w ≤ z + 1) →
    p x + q y ≤ r z + s w + loss

theorem no_loss (r s u v : Bool)
    (nest : (r || s) = true → u = true ∧ v = true) :
    Cost (weight r (u || v)) (weight s (u || v))
      (weight (r || s) u) (weight (r || s) v) 0 := by
  intro x y z w _ _ conserve equalize
  simpa using gate r s u v x y z w conserve equalize nest

/-- All other sites contribute the same integer at this visit. -/
inductive Sweep : Int → Int → Int → Prop where
  | start (a : Int) : Sweep a a 0
  | visit {a rest x y z w prior loss : Int} {p q r s : Int → Int}
      (previous : Sweep a (rest + (p x + q y)) prior)
      (budget : Cost p q r s loss)
      (left : -1 ≤ x ∧ x ≤ 1) (right : -1 ≤ y ∧ y ≤ 1)
      (conserve : x + y = z + w)
      (equalize : z ≤ w + 1 ∧ w ≤ z + 1) :
      Sweep a (rest + (r z + s w)) (prior + loss)

theorem sweep_bound {a b k : Int} (steps : Sweep a b k) : a ≤ b + k := by
  induction steps with
  | start => omega
  | visit _ h l r c e ih =>
    have := h _ _ _ _ l r c e
    omega

/-- With no positive loads left, each final weight is nonpositive.
The score at the opening therefore cannot exceed the sum of losses. -/
theorem still_active {initial final losses : Int}
    (steps : Sweep initial final losses)
    (shortage : losses < initial) : 0 < final := by
  have := sweep_bound steps
  omega

end Loom.JointConsent
