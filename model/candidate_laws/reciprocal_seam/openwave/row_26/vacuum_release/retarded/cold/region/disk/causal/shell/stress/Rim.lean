import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! One component of the local momentum identity, in normalized field units.
The spatial summation by parts, support and norm bounds are separate inputs. -/
namespace ReciprocalSeam.Rim
set_option autoImplicit false

/-- The centered momentum at a face before relocating half to each seam. -/
theorem change (B H D Dm Dp : ℝ) :
    -(B-H/3)*(D+Dp/6) + B*(D-Dm/6)
      = H*D/3 - ((B-H/3)*Dp+B*Dm)/6 := by ring

/-- The positive sign of the transfer term is for outgoing momentum. -/
theorem outgoing (a e B C H J D E S : ℝ) :
    let b := B-H/3
    let c := C-J/3
    (e*(D+E)/2-a*S/6+a*(B*C+b*c)/6)/3
      + a*((c-b)*(2*e+(c-b)/3)-(C-B)*(2*e-(C-B)/3))/12
    = (e*(D+E)/2+a*((B^2+C^2+b^2+c^2)/12-(S+e*(J-H))/6))/3 := by
  dsimp
  ring

/-- Directed seam sum S=∑ e². The spectral input is ‖H z‖² ≤ 9 S/2. -/
theorem collarNorm (B P S W L : ℝ)
    (spectral : L ≤ 9*S/2)
    (work : 6*W = P+S/2)
    (cross : B-2*P=L/9) :
    B+S/2 ≤ 12*W := by linarith

/-- The geometric-series errors multiply. -/
theorem splitTail (a d : ℝ) :
    (a*d)*((1-a)*d) ≤ (d/2)^2 := by
  nlinarith [sq_nonneg ((a-1/2)*d)]

assert_no_sorry change
assert_no_sorry outgoing
assert_no_sorry collarNorm
assert_no_sorry splitTail
end ReciprocalSeam.Rim
