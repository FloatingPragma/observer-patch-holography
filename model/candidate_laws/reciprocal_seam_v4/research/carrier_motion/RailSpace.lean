import Mathlib.Data.List.Pairwise
import Mathlib.Logic.Relation
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailSpace

/-- The same path cannot have strictly increasing service times in
both directions if it contains two or more edges. -/
theorem twoWayPath {E : Type} (date : E → ℕ) (path : List E)
    (outward : path.Pairwise fun i j => date i < date j)
    (inward : path.reverse.Pairwise fun i j => date i < date j) :
    path.length ≤ 1 := by
  rw [List.pairwise_reverse] at inward
  match path with
  | [] => simp
  | [_] => simp
  | a :: b :: _ =>
    have h : date a < date b :=
      (List.pairwise_cons.mp outward).1 b (by simp)
    have g : date b < date a :=
      (List.pairwise_cons.mp inward).1 b (by simp)
    exact False.elim ((Nat.lt_asymm h) g)

/-- The measured normalized phase lies within a radius smaller than
half the code separation. The direction is unique. -/
theorem direction {D M : Type} (point : D → M) (distance : M → M → ℝ)
    (triangle : ∀ a b c, distance a b ≤ distance a c + distance b c)
    (r : ℝ) (apart : ∀ i j, i ≠ j → r + r < distance (point i) (point j))
    (measurement : M) (i j : D)
    (h : distance (point i) measurement ≤ r)
    (g : distance (point j) measurement ≤ r) : i = j := by
  by_contra ne
  exact (not_le_of_gt (apart i j ne)) ((triangle _ _ measurement).trans
    (add_le_add h g))

/-- Propagate agreement of differences from a single shared reference.
The maps can have different local origins and axes. -/
theorem registration {D V : Type} [AddCommGroup V]
    (edge : D → D → Prop) (X Y : D → V)
    (rotate : V →+ V) (translate : V)
    (anchor : D) (origin : Y anchor = rotate (X anchor) + translate)
    (step : ∀ i j, edge i j → Y j - Y i = rotate (X j - X i))
    (x : D) (path : Relation.ReflTransGen edge anchor x) :
    Y x = rotate (X x) + translate := by
  induction path with
  | refl => exact origin
  | @tail i j _ h ih =>
    have s := step i j h
    rw [map_sub, ih] at s
    rw [sub_eq_iff_eq_add.mp s, ← add_assoc, sub_add_cancel]

assert_no_sorry twoWayPath
assert_no_sorry direction
assert_no_sorry registration

end ReciprocalSeamV4.RailSpace
