import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar comparison after applying the two physical effects to the same
purifications. All overlaps in the conclusions are squared. -/
namespace ReciprocalSeam.OW04.Sign

theorem sign_and_flag {p b a q f : ℝ}
    (match_floor : 972343/1000000 ≤ p)
    (ideal_floor : 73218/100000 ≤ b) (b_top : b ≤ 1)
    (signal : 0 ≤ a)
    (test : a ≤ 574/1000 → (p+b-1-a)^2 ≤ 4*a*(1-p)*(1-b))
    (flag : (q-1/2)^2 ≤ p*(1-p))
    (filter : 1-f ≤ 2*(1-p)) :
    574/1000 < a ∧ 336/1000 < q ∧ 944686/1000000 ≤ f := by
  refine ⟨?_, ?_, by linarith⟩
  · by_contra! h
    have hu := mul_le_mul (sub_le_sub_left match_floor 1)
      (sub_le_sub_left ideal_floor 1) (sub_nonneg.mpr b_top)
      (by linarith : (0:ℝ) ≤ 1 - 972343/1000000)
    have hv := mul_le_mul_of_nonneg_left hu signal
    have hw := mul_nonneg (show 0 ≤ (p+b-1-a) - 130523/1000000 by linarith)
      (show 0 ≤ (p+b-1-a) + 130523/1000000 by linarith)
    linarith only [hv,hw,test h,h]
  · by_contra! h
    have hp := mul_nonneg (sub_nonneg.mpr match_floor)
      (show 0 ≤ p + 972343/1000000 - 1 by linarith)
    have hq := mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ 1 - 336/1000 - q by linarith)
    linarith only [hp,hq,flag]

assert_no_sorry sign_and_flag
end ReciprocalSeam.OW04.Sign
