import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Four whole reply times on the route via A₁. Each sender uses its own
rate, each mirror its own fixed delay. The common propagation metric and
these additive delays are hypotheses about the replies. -/

namespace ReciprocalSeamV5.Replies

/-- Cross-multiplied to allow zero distance. Only nonnegativity of the two
sender delays and the A delay is needed for this implication. -/
theorem senderRatio {X : Type*} [PseudoMetricSpace X] (C T A F : X)
    {c t u v a f : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (ha : 0 ≤ a)
    (hCA : 4 * c = u + a + 2 * dist C A)
    (hCF : 7 * c = u + f + 2 * dist C F)
    (hTA : 9 * t = v + a + 2 * dist T A)
    (hTF : 6 * t = v + f + 2 * dist T F) :
    13 * dist C A ≤ 20 * dist C T := by
  have far : dist C F - dist T F ≤ dist C T := by
    linarith only [dist_triangle C T F]
  have near : dist T A - dist C A ≤ dist C T := by
    linarith only [dist_triangle T C A, dist_comm T C]
  have reversal : 3 * (c + t) ≤ 4 * dist C T := by
    linarith only [hCA, hCF, hTA, hTF, far, near]
  have gap : 3 * c + 2 * dist C A - 6 * t ≤ 2 * dist C T := by
    linarith only [hCA, hCF, hTF, far, ha, hv]
  linarith only [reversal, gap, hCA, hu, ha]

/-- A,C,T,F in that order on the real line, with zero hardware delays
and distinct positive clock units 1/2 and 11/30, achieve equality. -/
theorem senderRatioSharp :
    ∃ C T A F c t : ℝ, 0 < c ∧ 0 < t ∧ 0 < dist C A ∧
      4 * c = 2 * dist C A ∧ 7 * c = 2 * dist C F ∧
      9 * t = 2 * dist T A ∧ 6 * t = 2 * dist T F ∧
      13 * dist C A = 20 * dist C T := by
  refine ⟨0, 13/20, -1, 7/4, 1/2, 11/30, ?_⟩
  norm_num [Real.dist_eq]

assert_no_sorry senderRatio
assert_no_sorry senderRatioSharp

end ReciprocalSeamV5.Replies
