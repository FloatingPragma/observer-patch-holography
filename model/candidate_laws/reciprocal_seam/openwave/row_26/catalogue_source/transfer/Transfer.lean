import Mathlib.Data.Fintype.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.TransferStress
set_option autoImplicit false

/-- The selected mixture cancels both kinds of electric square and each
of the three magnetic squares. -/
theorem matched :
    let d : ℝ := 36/20
    d*(1/12-1/21)-9/140=0 ∧ d*(0-1/7)+9/35=0 ∧
    d*(1/3-1/3)=0 := by
  dsimp
  constructor
  · ring
  constructor <;> ring

/-- For a stationary mode the derivative of the additive price contracts
with the electric and magnetic second moments. Here v is the trace
on either side of the oscillator and d the fractional stiffness change. -/
theorem localPrice (k v W d : ℝ) (hk : 36-k ≠ 0)
    (hv : v*(36-k)=648*W) :
    W*18/(36-k)*d = v*d/36 := by
  field_simp
  nlinarith [congrArg (fun z : ℝ => z*d) hv]

/-- Once the diagonals agree any independent collection of local
gain changes has zero first variation. -/
theorem allGains (a b g : Fin 18 → ℝ) (h : ∀ i, a i=b i) :
    (∑ i, (a i-b i)*g i)/36=0 := by simp [h]

/-- Positive lower bound for the integrand after removing t².
Both oscillator prices are measured on the same clock. -/
theorem spectralGap (x : ℝ) (l : 0 ≤ x) (u : x ≤ 1) :
    x/12 ≤ 1/(1+x/8)-1/(1+7*x/29) := by
  have a : 0 < 1+x/8 := by linarith
  have b : 0 < 1+7*x/29 := by linarith
  have k : (1+x/8)*(1+7*x/29) ≤ (9/8)*(36/29) := by
    nlinarith [mul_nonneg l (sub_nonneg.mpr u)]
  have v := mul_le_mul_of_nonneg_left k l
  field_simp
  nlinarith

assert_no_sorry matched
assert_no_sorry localPrice
assert_no_sorry allGains
assert_no_sorry spectralGap
end ReciprocalSeam.TransferStress
