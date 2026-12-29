import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.SourceEcho

/-- Fixed directional travel times give round trips b and c. The four errors
bound the possible arrival slack on the four pairs with no paid path. -/
theorem unused_slack (b c t1 t2 h k e1 e2 e3 e4 : ℝ)
    (first : b+h ≤ t1) (second : c+k ≤ t2)
    (miss1 : t1 ≤ c+e1+e2) (miss2 : t2 ≤ b+e3+e4) :
    h+k ≤ e1+e2+e3+e4 := by linarith

/-- If earliest signals are attainable, each absent path interpreted as
physically impossible gives a strict upper bound, even with zero residence. -/
theorem no_fixed_round_trips (b c t1 t2 h k : ℝ)
    (wait1 : 0 ≤ h) (wait2 : 0 ≤ k)
    (first : b+h ≤ t1) (second : c+k ≤ t2)
    (miss1 : t1 < c) (miss2 : t2 < b) : False := by linarith

theorem one_missed_link (h k e1 e2 e3 e4 : ℝ)
    (total : h+k ≤ e1+e2+e3+e4) :
    (h+k)/4 ≤ e1 ∨ (h+k)/4 ≤ e2 ∨ (h+k)/4 ≤ e3 ∨ (h+k)/4 ≤ e4 := by
  by_cases a : (h+k)/4 ≤ e1
  · exact Or.inl a
  by_cases b : (h+k)/4 ≤ e2
  · exact Or.inr (Or.inl b)
  by_cases c : (h+k)/4 ≤ e3
  · exact Or.inr (Or.inr (Or.inl c))
  exact Or.inr (Or.inr (Or.inr (by linarith)))

assert_no_sorry unused_slack
assert_no_sorry no_fixed_round_trips
assert_no_sorry one_missed_link

end OPH.SourceEcho
