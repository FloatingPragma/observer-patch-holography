import Std

/-! A seam can compute the two contributions to its turn from histories.
The force convention and the measured implementation are in RING_MEMORY.md. -/
namespace Loom.RingMemory
open Lean.Grind

variable {K : Type} [CommRing K]

/-- Transfer to one end and contributions from its two incident rings.
The ring inputs include their orientations and inverse areas. -/
structure Report (K : Type) where
  gain : K
  left : K
  right : K

/-- Lists are newest first. The first coordinate is the accumulated signal,
the second its sum through the current write. -/
def accumulate (read : Report K → K) : List (Report K) → K × K
  | [] => (0, 0)
  | r :: rs =>
    let old := accumulate read rs
    let now := old.1 + read r
    (now, old.2 + now)

/-- Electric update and central angle, with kick before drift. -/
def link (h : K) : List (Report K) → K × K
  | [] => (0, 0)
  | r :: rs =>
    let old := link h rs
    let e := old.1 + r.gain - h * (r.left + r.right)
    (e, old.2 + h * e)

theorem local_history (h : K) (rs : List (Report K)) :
    (link h rs).1 =
      (accumulate Report.gain rs).1 -
      h * ((accumulate Report.left rs).1 + (accumulate Report.right rs).1) ∧
    (link h rs).2 =
      h * (accumulate Report.gain rs).2 -
      h^2 * ((accumulate Report.left rs).2 + (accumulate Report.right rs).2) := by
  induction rs with
  | nil =>
    simp only [link, accumulate]
    grind
  | cons r rs ih =>
    simp only [link, accumulate]
    rw [ih.1, ih.2]
    grind

/-- Pairwise inequality behind the weighted overlap bound, with
positive denominators cleared. The remainder is a square. -/
theorem overlap (a b w v : K) :
    a^2*v^2 + b^2*w^2 - 2*a*b*w*v = (a*v-b*w)^2 := by
  grind

/-- Only the off-diagonal terms of the quadratic form fluctuate
when the two independent reset coordinates are signs. -/
theorem remove_diagonal (a b c x y : K) (hx : x^2 = 1) (hy : y^2 = 1) :
    a*x^2 + 2*b*x*y + c*y^2 = a+c+2*b*x*y := by
  rw [hx, hy]
  grind

end Loom.RingMemory
