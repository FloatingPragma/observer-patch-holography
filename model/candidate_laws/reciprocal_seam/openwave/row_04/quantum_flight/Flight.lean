import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Algebra of the free packet and two comparisons. The calibrated oscillator,
vacuum, quantum readout and its optical implementation are explicit premises
outside this proof. -/

namespace ReciprocalSeam.OW04.Flight

/-- A staggered impulse and drift really do rotate the symmetric oscillator.
No common clock between the observers is used in this identity. -/
theorem step (x p k h v : ℝ) (freq : v^2 = k * (1 - h^2*k/4)) :
    let p' := p - h*k*x
    let x' := x + h*p'
    let c := 1-h^2*k/2
    let s := h*v
    c^2 + s^2 = 1 ∧
    v*x' = c*(v*x) + s*(p-h*k*x/2) ∧
    p'-h*k*x'/2 = c*(p-h*k*x/2) - s*(v*x) := by
  dsimp
  constructor
  · linear_combination h^2 * freq
  constructor
  · ring
  · linear_combination h*x * freq

/-- Every real angle preserves both quadratures together. -/
theorem rotation (a b c s : ℝ) (unit : c^2 + s^2 = 1) :
    (c*a+s*b)^2 + (c*b-s*a)^2 = a^2+b^2 := by
  linear_combination (a^2+b^2) * unit

/-- On each multimode word the balanced splitter detects both outputs
at least half of the time from two quanta onwards. -/
theorem both (m : ℕ) : (1:ℝ)/2 ≤ 1 - ((1:ℝ)/2)^(m+1) := by
  induction m with
  | zero => norm_num
  | succ m ih =>
    rw [pow_succ _ (m+1)]
    linarith

/-- Disjoint decomposition by number with an unrestricted further tail.
The joint lower bound costs no second count of the selected packet. -/
theorem packet (empty one many bothClicks mode joint : ℝ)
    (total : empty + one + many = 1)
    (double : many/2 ≤ bothClicks)
    (subset : mode ≤ joint + many) :
    1 - empty - 2*bothClicks ≤ one ∧ mode - 2*bothClicks ≤ joint := by
  constructor <;> linarith

end ReciprocalSeam.OW04.Flight
