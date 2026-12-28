import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.OrderedEchoShape

/-- x is short/(long-short). The two native block ratios are 2/3 and 4.
A factor K bounds the largest/smallest credited duration at either home. -/
theorem tick_distortion {x K : ℝ} (hK : 0 ≤ K)
    (atA : 3*x ≤ 2*K) (atB : 4 ≤ K*x) : 6 ≤ K^2 := by
  have h := mul_le_mul_of_nonneg_right atA hK
  nlinarith only [h, atB]

/-- With a common leg normalized to one, a strictly shorter positive base
gives an apex cosine greater than 1/2 by the Euclidean law of cosines. -/
theorem apex_cosine {b : ℝ} (hp : 0 < b) (hl : b < 1) :
    (1:ℝ)/2 < 1-b^2/2 := by
  nlinarith only [mul_pos (sub_pos.mpr hl) (show 0 < 1+b by linarith)]

/-- In a common duration unit, let S be the symmetrized A-B total and T the two
long totals (C has identical endpoints). The measured half-interval
contrasts cannot both equal 2*S-T. This holds with or without subtraction
of the recorded turnaround; u=1 includes it in the reciprocity equations. -/
theorem no_fixed_operation_ruler {S T a₂ a₅ b₀ b₁ b₂ b₄ b₅ u : ℝ}
    (hA₂ : 0 ≤ a₂) (hA₅ : 0 ≤ a₅) (hB₀ : 0 ≤ b₀) (hB₁ : 0 ≤ b₁)
    (hB₄ : 0 ≤ b₄) (hReceipt : 0 < b₂ + b₅)
    (hU : 0 ≤ u) (hOne : u ≤ 1)
    (atA : 2*S-T = -(1-u)*a₂-a₅)
    (atB : 2*S-T = 2*b₀+b₂+2*b₄+b₅+u*b₁) : False := by
  have a := mul_nonneg (sub_nonneg.mpr hOne) hA₂
  have b := mul_nonneg hU hB₁
  nlinarith only [atA, atB, a, b, hA₅, hB₀, hB₄, hReceipt]

end OPH.OrderedEchoShape
