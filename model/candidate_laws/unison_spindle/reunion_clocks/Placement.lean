import Std

/-! Compare two placements of the same readings on a closed charge route.
    The input records give the address on either side of each report.
    A move requires at least one transfer at both endpoints. -/
namespace Spindle.Reunion

variable {K : Type} [Lean.Grind.CommRing K]

structure Report (K : Type) where
  src : Nat
  dst : Nat
  rate : Nat → K
  quiet : Nat → Bool
  departure : quiet src → src = dst
  arrival : quiet dst → src = dst

/-- Each paired report contributes only when both addresses are quiet
    if the quiet control is requested. -/
def gap (r : Report K) (home atSite : Nat) (filter : Bool) : K :=
  if !filter || (r.quiet home && r.quiet atSite) then
    r.rate home - r.rate atSite
  else 0

def compareAt (home : Nat) (post filter : Bool) : List (Report K) → K
  | [] => 0
  | r :: rs => gap r home (if post then r.dst else r.src) filter +
                compareAt home post filter rs

def changes : List (Report K) → K
  | [] => 0
  | r :: rs => r.rate r.dst - r.rate r.src + changes rs

/-- On a closed route the two zero end terms may be included.
    Changing the placement then cancels every stationary contribution. -/
theorem placement (home : Nat) (xs : List (Report K)) :
    compareAt home false false xs - compareAt home true false xs = changes xs := by
  induction xs with
  | nil => simp [compareAt, changes]; grind
  | cons r rs ih =>
    simp [compareAt, changes, gap]
    grind

theorem quiet (home : Nat) (xs : List (Report K)) :
    compareAt home false true xs = compareAt home true true xs := by
  induction xs with
  | nil => rfl
  | cons r rs ih =>
    by_cases h : r.src = r.dst
    · simp [compareAt, h, ih]
    have a : r.quiet r.src = false := by
      cases he : r.quiet r.src with
      | false => rfl
      | true => exact (h (r.departure he)).elim
    have b : r.quiet r.dst = false := by
      cases he : r.quiet r.dst with
      | false => rfl
      | true => exact (h (r.arrival he)).elim
    simp [compareAt, gap, a, b, ih]

end Spindle.Reunion
