import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Transfer of a signed work calibration between the two physical instruments.
The six O/J coefficients are measurements of the working line; Z and M are
locally priced stock counts. The two fork balances are calibration premises.
This file makes no assumption about an electric coupling to the stocks. -/
namespace OPH.StockTransfer

theorem coefficients (a b g d : ℝ)
    (unitT : 55*a+b = 1) (unitZ : g = 1)
    (northTurn : 8*a+8*b+g = 0) (centerTurn : d+g+(55*a+b) = 0) :
    a = 1/48 ∧ b = -(7/48) ∧ g = 1 ∧ d = -2 := by
  exact ⟨by linarith, by linarith, unitZ, by linarith⟩

/-- The zero-response C,N,W inputs can occur in any amount on this menu.
Using real counts includes differences between two finite stock preparations. -/
theorem all_batches (a b g d t p y z m : ℝ)
    (unitT : 55*a+b = 1) (unitZ : g = 1)
    (northTurn : 8*a+8*b+g = 0) (centerTurn : d+g+(55*a+b) = 0) :
    a*(55*t+8*p+3*y) + b*(t+8*p+21*y) + g*z+d*m =
      t-p-3*y+z-2*m := by
  obtain ⟨ha,hb,hg,hd⟩ := coefficients a b g d unitT unitZ northTurn centerTurn
  rw [ha,hb,hg,hd]
  ring

end OPH.StockTransfer
