import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.ReciprocalSeam.MarkedFront

/-- If a stationary or moving receiver's record is already inside the chronological
future, it cannot be its earliest causally accessible record. In application U is
the unrestricted chronological future of emission in the proposed smooth domain. -/
theorem earlier_reachable {E : Type*} [TopologicalSpace E]
    {U : Set E} (openFuture : IsOpen U) (receiver : ℝ → E) (t : ℝ)
    (continuousAtArrival : ContinuousAt receiver t) (inside : receiver t ∈ U) :
    ∃ s : ℝ, s < t ∧ receiver s ∈ U := by
  have pre := continuousAtArrival (openFuture.mem_nhds inside)
  obtain ⟨ε, pos, within⟩ := Metric.mem_nhds_iff.mp pre
  refine ⟨t - ε/2, by linarith, within ?_⟩
  rw [Metric.mem_ball, Real.dist_eq, show t-ε/2-t = -(ε/2) by ring, abs_neg,
    abs_of_nonneg (by linarith : 0 ≤ ε/2)]
  linarith

/-- The two signed linear native field kicks remove every shared background.
An input seam and read seam with opposite incidence in their sole common face
give the oriented contribution plus h² times the source mark at the first read. -/
theorem signed_face_response (h baseline mark : ℝ) :
    h * (h * (baseline + mark)) - h * (h * baseline) = h^2 * mark := by ring

end OPH.ReciprocalSeam.MarkedFront
