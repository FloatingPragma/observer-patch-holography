import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of the cold release and the round shell. The continuum kernel,
calibration and angular moments in NOTE.md are inputs. -/
namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

theorem corner (m₂ m₄ t : ℝ) (h : m₂ = 3) (k : m₄ = 9/4) :
    (3*m₄-5*m₂/2)/4 + t*(3*m₄/2-m₂) = -3*(1-2*t)/16 := by
  rw [h,k]
  ring

theorem motion (S D t A F Jinv : ℝ) (offset : S*t = 3*D)
    (signal : A = F*Jinv*(S/6)*(-3*(1-2*t)/16)*2) :
    A = -F*(S-6*D)*Jinv/16 := by
  rw [signal]
  linear_combination F*Jinv/8 * offset

/-- Broad cap limit of motion versus the price estimate. -/
theorem broad (F Jinv : ℝ) (hf : 0 < F) (hj : 0 < Jinv) :
    -(F^3)*6*Jinv/16 = -F * (F^2*(3/2)^2*Jinv/6) ∧
    0 < F^2*(3/2)^2*Jinv/6 := by
  constructor
  · ring
  · exact div_pos (mul_pos (mul_pos (pow_pos hf 2)
      (pow_pos (by norm_num : (0:ℝ) < 3/2) 2)) hj) (by norm_num)

/-- Radial and tangential squared lengths change by u/r, v/r.
After boundary subtraction only u survives with factor one half. -/
theorem shell (a b u v : ℝ) :
    (b-a)*((u+2*v)*a+(u+2*v)*b)/2 - (b^2*v-a^2*v) =
      (b^2-a^2)*(u/2) := by ring

assert_no_sorry corner
assert_no_sorry motion
assert_no_sorry broad
assert_no_sorry shell

end
end ReciprocalSeam.Cold

namespace ReciprocalSeam.Cold
noncomputable section
set_option autoImplicit false

/-- The radial fluctuation ratio reuses the radial squared length.
An independent rate would still have to survive rotating the instrument. -/
theorem rate (u v δe radial rotated : ℝ)
    (first : radial = (δe-u)/2)
    (second : rotated = (δe-(u+3*v)/4)/2) :
    radial+u/2 = δe/2 ∧ radial-rotated = 3*(v-u)/8 := by
  rw [first,second]
  constructor <;> ring

/-- In static coordinates shared with the undisturbed pilot, the light
cone determines a conformal metric. An inward static mass has the opposite
lapse variation. The three equalities admit no nonzero mass. -/
theorem cone (u ν μ : ℝ)
    (radial : u/2-ν=0) (survey : μ=u/2) (clock : ν= -μ) : μ=0 := by
  linear_combination (radial + survey + clock)/2

/-- Even allowing bounded mismatches, the radial cone, volume and lapse
errors must cover twice the claimed mass. -/
theorem tolerance (u ν μ ec ev et : ℝ) (coneErr : u/2-ν ≤ ec)
    (volErr : μ-u/2 ≤ ev) (timeErr : ν+μ ≤ et) :
    2*μ ≤ ec+ev+et := by linarith

assert_no_sorry rate
assert_no_sorry cone
assert_no_sorry tolerance

end
end ReciprocalSeam.Cold
