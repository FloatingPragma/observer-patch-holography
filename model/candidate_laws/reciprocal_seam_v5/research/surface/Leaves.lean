import Init

/-!
Directed local arrival counts. The tree and instrument assumptions for these
scalar steps are in the surface experiment. Equal phases on successive
incident comparisons are excluded by the disjoint matching rule.
-/

namespace ReciprocalSeam.Surface

def wraps (x y : Nat) : Nat := if x < y then 0 else 1

def visits (x : Nat) : List Nat → Nat
  | [] => 1
  | y :: ys => wraps x y + visits y ys

def backwards (x : Nat) : List Nat → Nat
  | [] => 1
  | y :: ys => wraps y x + backwards y ys

def incident (x : Nat) : List Nat → Prop
  | [] => True
  | y :: ys => x ≠ y ∧ incident y ys

theorem lengthFromReceipts (x : Nat) (xs : List Nat) (p : incident x xs) :
    visits x xs + backwards x xs = xs.length + 2 := by
  induction xs generalizing x with
  | nil => rfl
  | cons y ys ih =>
    simp only [incident] at p
    have h := ih y p.2
    have e : wraps x y + wraps y x = 1 := by
      unfold wraps
      split <;> split <;> omega
    simp only [visits, backwards, List.length_cons]
    omega

-- The third edge meets a waiting marker between the other two precisely
-- in these three orders on a repeated matching.
def passes (a b c : Nat) : Prop :=
  (a < c ∧ c < b) ∨ (c < b ∧ b < a) ∨ (b < a ∧ a < c)

theorem cyclic (a b c : Nat) (ab : a ≠ b) (bc : b ≠ c) (ca : c ≠ a) :
    wraps a b + wraps b c + wraps c a = 2 ↔ passes a b c := by
  unfold wraps passes
  split <;> split <;> split <;> omega

-- The projection of leaf k onto a path of length d is at p, at distance h from k.
theorem signature (j p d h : Int) :
    max (p+h-j) (d-p+h-(d-j)) = h + max (p-j) (j-p) := by
  omega

end ReciprocalSeam.Surface
