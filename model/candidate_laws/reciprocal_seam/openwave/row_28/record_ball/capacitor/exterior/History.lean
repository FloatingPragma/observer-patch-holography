import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Adaptive comparison on unnormalized states. The clock or instrument
selected at the next step may depend on every earlier measured result. -/
namespace ReciprocalSeam.Exterior

variable {State Shift Outcome : Type}

/-- The local step giving the particular next reading. -/
def follow (step : List Outcome → Outcome → State → State) :
    List Outcome → List Outcome → State → State
  | _, [], s => s
  | prior, y :: rest, s => follow step (y :: prior) rest (step prior y s)

/-- A fixed weight-preserving symmetry suffices at each appointment.
The symmetry can evolve as a function of the previous record. -/
theorem same_history
    (step : List Outcome → Outcome → State → State)
    (move : Shift → State → State)
    (next : List Outcome → Outcome → Shift → Shift)
    (weight : State → ℝ)
    (normal : ∀ z s, weight (move z s) = weight s)
    (action : ∀ past y z s,
      step past y (move z s) = move (next past y z) (step past y s))
    (past word : List Outcome) (z : Shift) (s : State) :
    weight (follow step past word (move z s)) =
      weight (follow step past word s) := by
  induction word generalizing past z s with
  | nil => exact normal z s
  | cons y rest ih =>
    rw [follow, follow, action]
    exact ih _ _ _

/-- Free propagation preserves the symplectic area of the confined plane. -/
theorem bracket (l x y a b : ℝ) :
    (x + (y-l*x/3)/3) * (b-l*a/3) - (y-l*x/3) * (a+(b-l*a/3)/3) =
       x*b - y*a := by ring

assert_no_sorry same_history
assert_no_sorry bracket

end ReciprocalSeam.Exterior
