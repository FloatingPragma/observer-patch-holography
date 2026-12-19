import Std

/-! Additive comparisons of identified meetings. No common origin is required. -/
namespace Spindle.Meetings

open Lean.Grind
variable {F : Type} [CommRing F]

/-- At the relay the arrival precedes the second departure.
Subtract that wait to obtain the sum over four intermediate intervals. -/
theorem subtract_wait (a b c d e f g h : F) :
    (h-a)-(e-d) = (b-a)+(c-b)+(d-c)+(f-e)+(g-f)+(h-g) := by grind

/-- Two first-to-second intervals in each direction. The final meetings
are x and y after the first meetings at their respective homes. -/
theorem close (a b c d e f x y gap : F)
    (u : b-a = gap) (v : c-b = gap) (r : c-d = x)
    (s : e-d = gap) (t : f-e = gap) (w : f-a = y) :
    4*gap = x+y := by
  have h : (b-a)+(c-b)+(e-d)+(f-e) = (c-d)+(f-a) := by grind
  rw [u, v, s, t, r, w] at h
  grind

/-- Subdividing a hand path at any shared meeting preserves the sum. -/
theorem hand (start finish meeting rate : F) :
    rate*(meeting-start)+rate*(finish-meeting) = rate*(finish-start) := by grind

/-- A one-step recurrence uses successive integer turns directly.
At m = 1, n = 3 the initial signed error is r-3. -/
theorem alias (r m n : F) (ratio : r*r = 3*r-1) :
    r*n-(3*n-m) = (3-r)*(r*m-n) := by
  have h := congrArg (fun z => z*m) ratio
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- One observed pair of second arrivals and a mixed pair suffice. -/
theorem common_profile (a b : F) (short : 4*a = a+a)
    (mixed : 4*a = a+(a+b)) : a = 0 ∧ b = 0 := by grind

/-- If the short loop's four forward and two backward intervals
are in the same band then the band has at least a factor of two. -/
theorem spread (a b c d x y lo hi : F)
    (same : a+b+c+d = x+y) (h₁ : lo ≤ a) (h₂ : lo ≤ b)
    (h₃ : lo ≤ c) (h₄ : lo ≤ d) (h₅ : x ≤ hi) (h₆ : y ≤ hi) :
    2*lo ≤ hi := by grind

end Spindle.Meetings
