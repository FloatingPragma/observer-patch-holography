import Std

/-! A conditional echo comparison. Times, turnaround allowances and
    ranges are in the sender's own calibrated units. -/
namespace Spindle.ReturnClock

/-- Two-way light range in time units with a separate turnaround. -/
def echo (elapsed range delay : Rat) : Prop :=
  0 < range ∧ 0 ≤ delay ∧ elapsed = 2 * range + delay

/-- A common turnaround would determine the change. -/
theorem calibrated (a b r s w : Rat) (h : echo a r w) (k : echo b s w) :
    b - a = 2 * (s - r) := by
  unfold echo at *
  grind

/-- A measured increase above the turnaround uncertainty
    forces growth for every admissible pair. -/
theorem resolved (a b r s u v e : Rat) (h : echo a r u) (k : echo b s v)
    (bound : v - u ≤ e) (read : e < b - a) : r < s := by
  unfold echo at *
  grind

/-- With equal positive durations, any two ranges inside the
    half-duration bound work, independently at the two emissions. -/
theorem tied (a r s : Rat) (hr : 0 < r) (hs : 0 < s)
    (xr : 2 * r ≤ a) (xs : 2 * s ≤ a) :
    ∃ u v, echo a r u ∧ echo a s v := by
  refine ⟨a - 2 * r, a - 2 * s, ?_⟩
  unfold echo
  grind

/-- Express two sender periods in quarter-period units. -/
theorem two :
    (echo 8 1 6 ∧ echo 8 3 2) ∧
    (echo 8 2 4 ∧ echo 8 2 4) ∧
    (echo 8 3 2 ∧ echo 8 1 6) := by
  unfold echo
  repeat' constructor
  all_goals grind

end Spindle.ReturnClock
