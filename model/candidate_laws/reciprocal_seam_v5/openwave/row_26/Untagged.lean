import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Classical randomized readout after v5 World route inversion.
    The preceding sharp probabilities are checked by integer arithmetic. -/
namespace V5World.Untagged

/-- Subtract the fourth outcome independently on each inverse. -/
theorem undo (x y p q a b : ℝ)
    (one : p = x + y / 2 + a) (two : q = y + x / 2 + b) :
    (4*(p-a) - 2*(q-b))/3 = x ∧ (4*(q-b) - 2*(p-a))/3 = y := by
  constructor <;> linarith

/-- The randomization is unique on label contrasts.
    u and v already include the probabilities of choosing each inverse. -/
theorem unique (x y u v : ℝ) (first : u + v/2 = x) (second : v + u/2 = y) :
    u = (4*x-2*y)/3 ∧ v = (4*y-2*x)/3 := by
  constructor <;> linarith

/-- x and y are signed frequencies (active less blank).
    A failed thinning sends a fair sign. -/
theorem randomize (x y u v : ℝ) :
    ((4*u - 2*v)/3)*(x + y/2) + ((4*v - 2*u)/3)*(y + x/2) =
      u*x + v*y := by ring

/-- g is the assigned mass of a slot on the common-letters event.
    The other two events certify a route. -/
theorem slots (x y g : ℝ) :
    (25/64)*g + (37/64)*((64*x-25*g)/37) = x ∧
    (5/8)*g + (1/8)*(8*y-5*g) = y := by
  constructor <;> ring

end V5World.Untagged
