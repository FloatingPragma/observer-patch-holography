import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Work seen on two groups of spokes through one bridge. -/
namespace ReciprocalSeam.BridgeWork
set_option autoImplicit false

/-- Every charged crossing is priced from the current signed bridge reading.
A free advance preserves it on a bridge. -/
noncomputable def price (x d : ℝ) := ((x+d)^2-x^2)/36

theorem join (x d e : ℝ) :
    price x d + price (x + d) e = price x (d+e) := by
  unfold price
  ring

theorem restored (x d : ℝ) : price x d + price (x + d) (-d) = 0 := by
  rw [join]
  unfold price
  ring

/-- The zero and upper inputs pay 17/2 for one mismatch on a sharp word.
Each group has two neighbours. A single changed end interpolates the costs
with the measured swap probability p. -/
noncomputable def spokes (p vac : ℝ) :=
  ((1-p)*vac + p*(2-vac))*(8+1/2)

theorem simultaneous (p n : ℝ) :
    spokes p n - spokes 0 n = 17*p*(1-n) ∧
    spokes (1-p) n - spokes 1 n = -17*p*(1-n) := by
  unfold spokes
  constructor <;> ring

theorem return_control : spokes 0 1 - spokes 1 1 = 0 ∧
    spokes 1 0 - spokes 0 0 = 17 := by
  unfold spokes
  constructor <;> ring

/-- A calibration amount and a work-only blank identify the two
coefficients of a linear response on this span, if measured. -/
theorem calibration (a b x y g : ℝ)
    (stored : a*17 = g*17)
    (contrast : b*(25/1224) = g*(25/1224)) :
    a*x+b*y = g*(x+y) := by
  have ha : a = g := by linarith
  have hb : b = g := by linarith
  rw [ha,hb]
  ring

assert_no_sorry join
assert_no_sorry restored
assert_no_sorry simultaneous
assert_no_sorry return_control
assert_no_sorry calibration
end ReciprocalSeam.BridgeWork
