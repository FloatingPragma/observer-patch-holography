import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamDimension

/-- After multiplying by x, the spherical mean's squared envelope decreases. -/
theorem envelope (x f g h : ℝ) (e : x*h+3*g+x*f=0) :
    x*(2*f*g+2*g*h) = -6*g^2 := by
  linear_combination 2*g*e

theorem tail (f g : ℝ) (e : f^2+g^2 < 4/225) : -(2/15) < f := by
  by_contra! hc
  nlinarith [sq_nonneg g]

/-- Seventh order truncation after x²=25 t. -/
noncomputable def poly (t : ℝ) : ℝ :=
  1-25/8*t+625/192*t^2-15625/9216*t^3+390625/737280*t^4
    -9765625/88473600*t^5+244140625/14863564800*t^6
    -6103515625/3329438515200*t^7

theorem lower (t : ℝ) (h : 0 ≤ t) (u : t ≤ 1) : -(2/15) < poly t := by
  have hp : 0 ≤ 1-t := by linarith
  have e : poly t + 131181/1000000 =
      (1+131181/1000000)*(1-t)^7+
      7*(31/56+131181/1000000)*t*(1-t)^6+
      21*(151/576+131181/1000000)*t^2*(1-t)^5+
      35*(4987/64512+131181/1000000)*t^3*(1-t)^4+
      35*(131181/1000000-35383/1032192)*t^4*(1-t)^3+
      21*(131181/1000000-7135801/74317824)*t^5*(1-t)^2+
      7*(131181/1000000-517559831/4161798144)*t^6*(1-t)+
      (131181/1000000-17470274417/133177540608)*t^7 := by
    unfold poly
    ring
  have pos : 0 ≤ poly t + 131181/1000000 := by
    rw [e]
    norm_num
    positivity
  linarith

theorem weighted {ι : Type} [Fintype ι] (w f : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hf : ∀ i, -(2/15) ≤ f i) :
    -(2/15)*(∑ i, w i) ≤ ∑ i, w i*f i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (hf i) (hw i)

assert_no_sorry envelope
assert_no_sorry tail
assert_no_sorry lower
assert_no_sorry weighted

end ReciprocalSeamV4.SeamDimension
