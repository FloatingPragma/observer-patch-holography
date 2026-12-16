import Init

/-!
Scalar checks for the tree cut, the electric price of a transported
orientation and the signed work of a sequence of live matchings.
-/

namespace ReciprocalSeam.Formation
open Lean.Grind

-- Integer fields at the ends of a crossing.
theorem edgeCost (e : Int) : 5 ≤ e*e + (e+3)*(e+3) := by
  have p : 0 ≤ (e+1)*(e+2) := by
    by_cases h : 0 ≤ e+1
    · exact Int.mul_nonneg h (by omega)
    · have h' := Int.mul_nonneg (show 0 ≤ -(e+1) by omega)
        (show 0 ≤ -(e+2) by omega)
      grind
  grind

def incoming : List Int → Int
  | [] => 0
  | e :: tail => e*e + incoming tail

def outgoing : List Int → Int
  | [] => 0
  | e :: tail => (e+3)*(e+3) + outgoing tail

theorem pathCost (path : List Int) :
    5 * (path.length : Int) ≤ incoming path + outgoing path := by
  induction path with
  | nil => simp [incoming, outgoing]
  | cons e tail ih =>
    have h := edgeCost e
    simp only [incoming, outgoing, List.length_cons, Int.natCast_add, Int.cast_ofNat_Int]
    omega

variable {F : Type} [CommRing F]

-- A fair exchange preserves the sum of incoming launch weights.
theorem fair (a b c : F) (left : 2*c=a+b) : c+c=a+b := by
  rw [← left]
  grind

-- With L links, the two squared electric sums are 9n and 9(L−n).
theorem pathSpread (n l : F) :
    (9*n - 9*(l-n))^2 = 81*(2*n-l)^2 := by grind

-- Four times the difference of the two squared endpoint readings.
theorem crossTerm (a b c d : F) :
    ((a-b)^2+(c-d)^2)-((a+b)^2+(c+d)^2) = -4*(a*b+c*d) := by grind

structure Contact (R : Type) where
  before : R
  after : R
  initial : R
  final : R

def paid (old : F) : List (Contact F) → F
  | [] => -old
  | r :: rs => r.before-old+paid r.after rs

def balanced (start stop : F) : List (Contact F) → Prop
  | [] => start = stop
  | r :: rs => start = r.initial ∧ r.before+r.initial = r.after+r.final ∧
      balanced r.final stop rs

theorem controller (start stop old : F) (records : List (Contact F))
    (ok : balanced start stop records) :
    paid old records = stop-start-old := by
  induction records generalizing start old with
  | nil =>
    simp only [balanced] at ok
    simp only [paid]
    grind
  | cons r rs ih =>
    simp only [balanced] at ok
    have h := ih r.final r.after ok.2.2
    simp only [paid]
    grind

end ReciprocalSeam.Formation
