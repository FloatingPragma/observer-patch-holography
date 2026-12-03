import Mathlib.Tactic

namespace ReciprocalSeam.ForwardEcho

/-- One uniform face step after the routed charge has changed the oriented
sum x. The two-component reading includes the magnetic register. -/
def step (drive : ℚ) (s : ℚ × ℚ) (n : ℚ) : ℚ × ℚ :=
  let x := s.1 + drive * n
  (x / 3 + 2 * s.2, s.2 - x / 3)

/-- Both schedules use six forward field updates. Their summed electric
and magnetic readings agree for all common initial readings. -/
theorem common_terminal (drive x b : ℚ) :
    ([2, -2, 2, -2, 2, -2] : List ℚ).foldl (step drive) (x,b) =
      ([-1, 2, -1, 1, -2, 1] : List ℚ).foldl (step drive) (x,b) := by
  apply Prod.ext <;> simp only [List.foldl_cons, List.foldl_nil, step] <;> ring

/-- The shorter five-step pair still cancels both field readings. -/
theorem five_terminal (drive x b : ℚ) :
    ([-2, 2, 0, -2, 2] : List ℚ).foldl (step drive) (x,b) =
      ([1, -2, 0, 2, -1] : List ℚ).foldl (step drive) (x,b) := by
  apply Prod.ext <;> simp only [List.foldl_cons, List.foldl_nil, step] <;> ring

end ReciprocalSeam.ForwardEcho
