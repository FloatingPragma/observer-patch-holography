import Std

/-!
At one fixed colour, the weak rank-two tensor is a 2 × 2 array.
These coefficient identities apply separately to real and imaginary
parts with common denominators cleared. The contrast identity is
polynomial. The file does not prove an experimental calibration.
-/

namespace ReciprocalSeam.Contact

abbrev Block := Int × Int × Int × Int

/-- The weak diagonal generator leaves only the diagonal of the
absorption map. Commuting with X then identifies its entries. -/
theorem absorb (a b c d : Int)
    (z : b = -b ∧ c = -c)
    (x : a = d ∧ b = c) :
    (a,b,c,d) = ((a,0,0,a) : Block) := by
  simp only [Prod.mk.injEq]
  grind

/-- On the two outputs of emission, Z ⊗ I + I ⊗ Z forces the
diagonal to vanish and X ⊗ I + I ⊗ X gives opposite cross terms. -/
theorem emit (a b c d : Int)
    (z : 2*a = 0 ∧ 2*d = 0)
    (x : b + c = 0 ∧ a + d = 0) :
    (a,b,c,d) = ((0,b,-b,0) : Block) := by
  simp only [Prod.mk.injEq]
  grind

/-- The entries of (U ⊗ U) ε for U = [[a,b],[c,d]]. -/
theorem determinant (a b c d : Int) :
    (a*b - b*a, a*d - b*c, c*b - d*a, c*d - d*c) =
    ((0, a*d - b*c, -(a*d - b*c), 0) : Block) := by
  simp only [Prod.mk.injEq]
  grind

/-- Exchanging the two inputs first leaves the same outgoing electric
record on each branch. The signed collar is retained separately. -/
theorem dressed (field first second final : Int) :
    field + (second - first) + (final - second) =
    field + (final - first) := by omega

/-- Applying the turn on the first arm before I - SWAP. Its
diagonal outputs with equal weak letters cancel. -/
theorem odd (a b c d : Int) :
    (-b - -b, a - -d, -d - a, c - c) =
    ((0,a+d,-(a+d),0) : Block) := by
  simp only [Prod.mk.injEq]
  grind

theorem reversal (evenPart oddPart : Int) :
    (evenPart + oddPart)^2 - (evenPart - oddPart)^2 =
    4 * evenPart * oddPart := by grind

/-- Every product of probes independent of a spectator label stays
independent of that label, including at the empty word. -/
theorem unchanged {α β : Type} (ops : List (α → α)) (s : α) (k : β) :
    ops.foldl (fun (p : α × β) f => (f p.1, p.2)) (s,k) =
    (ops.foldl (fun a f => f a) s, k) := by
  induction ops generalizing s with
  | nil => rfl
  | cons op ops ih => exact ih (op s)

end ReciprocalSeam.Contact
