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

/-- Charged and neutral stocks booked on the same four-step calendar produce
the same terminal circulation and magnetic word from common initial readings.
The scalar drive is the charge in the corresponding branch. -/
theorem joint_birth_terminal (charge₁ charge₂ x b : ℚ) :
    ([3, -7, 7, -3] : List ℚ).foldl (step charge₁) (x, b) =
      ([3, -7, 7, -3] : List ℚ).foldl (step charge₂) (x, b) := by
  apply Prod.ext <;> simp only [List.foldl_cons, List.foldl_nil, step] <;> ring

end ReciprocalSeam.ForwardEcho
