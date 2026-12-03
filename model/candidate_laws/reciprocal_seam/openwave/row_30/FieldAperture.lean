import Mathlib.Tactic

namespace ReciprocalSeam.FieldAperture

/-- Numerators of the six common outward electric differences and the
    magnetic difference, with denominators 3^(n+1) and 3^n. -/
def numerators : Nat → Int × Int
  | 0 => (-1, -1)
  | n + 1 =>
    let (a, b) := numerators n
    (a + 3 * b, 3 * b - 2 * a)

theorem both_remainders (n : Nat) :
    (numerators n).1 % 3 = 2 ∧ (numerators n).2 % 3 = 2 := by
  induction n with
  | zero => decide
  | succ n ih =>
    rcases ih with ⟨a, b⟩
    simp only [numerators]
    constructor <;> omega

/-- A missing electric-rim or magnetic-face register always retains a
    distinguishing branch label at every unforced integer lag. -/
theorem neither_zero (n : Nat) : (numerators n).1 ≠ 0 ∧ (numerators n).2 ≠ 0 := by
  have h := both_remainders n
  constructor <;> omega

end ReciprocalSeam.FieldAperture
