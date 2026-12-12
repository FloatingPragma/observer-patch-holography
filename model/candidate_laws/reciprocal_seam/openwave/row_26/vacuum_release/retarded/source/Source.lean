import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-!
Finite identities for the four-position source. Inputs are the real adjacent
sign means, one-hop visibility F and regular chart coordinates. The native
exchange identification and transfer to the remote probe are separate steps.
-/

namespace OPH.RetardedSource
noncomputable section

/-- Sum the three internal odd probabilities and the six boundary readings. -/
def work (F l h r : ℝ) :=
  (1 - F*l)/4 + (1 - F*h)/4 + (1 - F*r)/4 + 6*(1/2)

/-- Isotropic inverse inertia after averaging the six orientations. -/
def recoil (F l h r : ℝ) := F*(l+h+r)/24

theorem mirror (F h x y t : ℝ) (ht : t^2 = 3) :
    (F/12*(2*((x+t*y)/2)^2+h*x^2) +
      F/12*(2*((x-t*y)/2)^2+h*x^2))/2 =
      F/12*(1/2+h)*x^2 + F/8*y^2 := by
  linear_combination (F*y^2/24) * ht

theorem mirror_positive (F h : ℝ) (vis : 0 < F) (sign : -(1/2) < h) :
    0 < F/12*(1/2+h) ∧ 0 < F/8 := by
  have hs : 0 < 1/2+h := by linarith
  constructor <;> positivity

theorem half_trace (F h : ℝ) :
    (F/12*(1/2+h) + F/8)/2 = recoil F 1 h 1 := by
  unfold recoil
  ring

theorem source_contrast (F h : ℝ) :
    work F 1 h 1 - work F 1 0 1 = -h*F/4 ∧
    work F 1 h 1 - work F 1 0 1 =
      6*(recoil F 1 0 1 - recoil F 1 h 1) := by
  unfold work recoil
  constructor <;> ring

theorem matched_control (F : ℝ) :
    work F 1 (-(1/4)) 1 = work F (7/8) 0 (7/8) ∧
    recoil F 1 (-(1/4)) 1 = recoil F (7/8) 0 (7/8) ∧
    (1 - F * (-(1/4)))/4 - (1 - F*0)/4 = F/16 := by
  unfold work recoil
  refine ⟨?_, ?_, ?_⟩ <;> ring

assert_no_sorry mirror
assert_no_sorry mirror_positive
assert_no_sorry half_trace
assert_no_sorry source_contrast
assert_no_sorry matched_control

end
end OPH.RetardedSource
