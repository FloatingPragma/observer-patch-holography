import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Bearing
set_option autoImplicit false

/-- The translated mark commutes with the earlier encounters. At the
last one the final reader is insensitive to that exchange. -/
theorem terminal {M : Type} [Monoid M] (gate inverse mark reader phase : M)
    (undo : inverse * gate = 1) (blind : reader * gate = gate * reader)
    (shift : reader * mark = mark * phase * reader) :
    inverse * reader * gate * mark = mark * phase * reader := by
  rw [mul_assoc inverse, blind, ← mul_assoc, undo, one_mul, shift]

/-- In the colour difference basis both arms use the same middle input.
The third calibrated vector can belong to any transverse colour axis. -/
theorem oriented (a m f g k : ℝ) :
    ((a+f)*m-m*(a+g))*k = -m*(g-f)*k := by ring

theorem accounts (a m f g : ℝ) :
    ((a+g)-(g-f))*m-m*(a+f) = 0 := by ring

assert_no_sorry terminal
assert_no_sorry oriented
assert_no_sorry accounts
end ReciprocalSeam.Bearing
