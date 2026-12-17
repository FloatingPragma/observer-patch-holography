import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The inputs are first detectable changes on matched copies. Only the
quantitative bound requires a common delay unit and a propagation model. -/

namespace ReciprocalSeamV5.Replies

/-- At one propagation point each sender's common travel time can be absorbed
into its offset. No separate strictly increasing clocks can then reverse the
order of the same two fixed mirror delays. -/
theorem noCoincidence {ca cf ta tf : ℕ} (hC : ca < cf) (hT : tf < ta)
    {C T : ℕ → ℝ} (c : StrictMono C) (t : StrictMono T) :
    ¬ ∃ u v a f : ℝ, C ca = u + a ∧ C cf = u + f ∧ T ta = v + a ∧ T tf = v + f := by
  rintro ⟨u, v, a, f, ca', cf', ta', tf'⟩
  linarith only [c hC, t hT, ca', cf', ta', tf']

/-- Four one-sided bounds on leg changes suffice. In particular outgoing and
incoming legs may differ. Error ε applies to each whole reported delay. -/
theorem directedBound {ca cf ta tf u v a f D ε : ℝ}
    {cA Ac cF Fc tA At tF Ft : ℝ}
    (hca : |ca - (u + a + cA + Ac)| ≤ ε)
    (hcf : |cf - (u + f + cF + Fc)| ≤ ε)
    (hta : |ta - (v + a + tA + At)| ≤ ε)
    (htf : |tf - (v + f + tF + Ft)| ≤ ε)
    (co : cF - cA ≤ D) (ci : Fc - Ac ≤ D)
    (to' : tA - tF ≤ D) (ti : At - Ft ≤ D) :
    ((cf - ca) + (ta - tf) - 4 * ε) / 4 ≤ D := by
  linarith only [(abs_le.mp hca).1, (abs_le.mp hcf).2, (abs_le.mp hta).2,
    (abs_le.mp htf).1, co, ci, to', ti]

/-- When reciprocal travel times are distances, the triangle inequality
supplies the four bounds. Even a pseudometric must separate the two mirrors
if the observed sum of gaps exceeds four times the delay error. -/
theorem metricBound {X : Type*} [PseudoMetricSpace X] (C T A F : X)
    {ca cf ta tf u v a f ε : ℝ}
    (hca : |ca - (u + a + dist C A + dist A C)| ≤ ε)
    (hcf : |cf - (u + f + dist C F + dist F C)| ≤ ε)
    (hta : |ta - (v + a + dist T A + dist A T)| ≤ ε)
    (htf : |tf - (v + f + dist T F + dist F T)| ≤ ε) :
    ((cf - ca) + (ta - tf) - 4 * ε) / 4 ≤ dist A F := by
  apply directedBound hca hcf hta htf
  · linarith only [dist_triangle C A F]
  · linarith only [dist_triangle F A C, dist_comm F A]
  · linarith only [dist_triangle T F A, dist_comm F A]
  · linarith only [dist_triangle A F T]

assert_no_sorry noCoincidence
assert_no_sorry directedBound
assert_no_sorry metricBound

end ReciprocalSeamV5.Replies
