import Mathlib.Tactic

namespace OPH.PassageWork

/-- In one stationary reconstruction, outbound and inbound travel each span
    the caller--target distance. The two readings at the target bracket a
    middle interval of duration h in the caller's time units. -/
theorem range_budget (d c outbound h inbound total : ℝ)
    (speed : 0 ≤ c) (away : d ≤ c * outbound) (back : d ≤ c * inbound)
    (elapsed : outbound + h + inbound ≤ total) :
    2 * d + c * h ≤ c * total := by
  have budget := mul_le_mul_of_nonneg_left elapsed speed
  linarith [show c * (outbound + h + inbound) =
      c * outbound + c * h + c * inbound by ring]

/-- The same positive coordinate duration for each of the two inner credits
    and for the single enclosing credit contradicts this stationary reading. -/
theorem two_inside_one (d c tick : ℝ) (distance : 0 ≤ d) (speed : 0 < c)
    (duration : 0 < tick) : ¬ (2 * d + c * (2 * tick) ≤ c * tick) := by
  have positive := mul_pos speed duration
  nlinarith

/-- These four endpoint comparisons alone permit distinct separations even
    when the three durations and the propagation speed ceiling are fixed. -/
example : ∀ d ∈ ({1, 2} : Set ℝ),
    d ≤ (1 : ℝ) * 3 ∧ d ≤ (1 : ℝ) * 3 ∧
    (3 : ℝ) + 2 + 3 = 8 ∧ 2 * d + 1 * 2 ≤ 1 * 8 := by
  intro d hd
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hd
  rcases hd with rfl | rfl <;> norm_num

end OPH.PassageWork
