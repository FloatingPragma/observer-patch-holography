import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.ByContra
import Mathlib.Util.AssertNoSorry

/-!
A finite comparison at two endpoints of a measured hand route. The
duration bound is supplied by the segment estimate Thread.Radar.span
on the chosen optical interpretation. The directions and units are
not selected by these inequalities.
-/

namespace Thread.Brackets

/-- Given the two recorded paths, excess duration forces at least one
additional reference-clock comparison. Only the two relevant absences
are involved. P and F are the lower event's emission and return labels,
Q and G the upper event's. Inputs p and f are the first recorded
past bound and last recorded future bound, respectively. -/
theorem extra {p f P F Q G D E τ : ℝ}
    (recorded : p ≤ P) (returning : G ≤ f)
    (past : P ≤ Q) (future : F ≤ G)
    (duration : τ ^ 2 ≤ (Q-P)*(G-F))
    (large : D*E < τ ^ 2) :
    p + D ≤ Q ∨ F ≤ f - E := by
  by_contra! h
  have left : Q-P ≤ D := by linarith [h.1]
  have right : G-F ≤ E := by linarith [h.2]
  have cap := mul_le_mul left right (sub_nonneg.mpr future)
    ((sub_nonneg.mpr past).trans left)
  exact (not_lt_of_ge (duration.trans cap)) large

/-- The first delivery's two moving writes use bins of width 1 and 2. -/
theorem first {P F Q G s : ℝ}
    (recorded : 2 ≤ P) (returning : G ≤ 8)
    (past : P ≤ Q) (future : F ≤ G)
    (duration : (2*s)^2 ≤ (Q-P)*(G-F))
    (large : 1 < 2*s^2) :
    3 ≤ Q ∨ F ≤ 6 := by
  have h := extra (D:=1) (E:=2) recorded returning past future duration
    (by linarith)
  rcases h with h | h
  · exact Or.inl (by linarith)
  · exact Or.inr (by linarith)

/-- The second delivery repeats both bins. -/
theorem second {P F Q G s : ℝ}
    (recorded : 12 ≤ P) (returning : G ≤ 28)
    (past : P ≤ Q) (future : F ≤ G)
    (duration : (2*s)^2 ≤ (Q-P)*(G-F))
    (large : 1 < 2*s) :
    13 ≤ Q ∨ F ≤ 27 := by
  have h := extra (D:=1) (E:=1) recorded returning past future duration
    (by nlinarith [sq_nonneg (2*s-1)])
  rcases h with h | h
  · exact Or.inl (by linarith)
  · exact Or.inr (by linarith)

/-- Allow an extra h per side of each of two repeated bins.
Two full proper units require at least half a unit per side. -/
theorem widen {h : ℝ} (positive : 0 ≤ h)
    (clock : 4 ≤ (1+2*h)*(1+2*h)) : 1 ≤ 2*h := by
  by_contra! hsmall
  nlinarith [mul_pos (sub_pos.mpr hsmall) (show 0 < 3+2*h by linarith)]

/-- The first mixed comparison fails with two waiting units alone. -/
theorem mixed {s : ℝ} (forward : 0 ≤ s)
    (clock : (2+s)^2 ≤ 2) : False := by
  nlinarith [sq_nonneg s]

assert_no_sorry extra
assert_no_sorry first
assert_no_sorry second
assert_no_sorry widen
assert_no_sorry mixed

end Thread.Brackets
