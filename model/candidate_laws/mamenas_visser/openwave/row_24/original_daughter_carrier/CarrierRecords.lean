import Mathlib.Tactic

namespace OPH.MamenasVisser.OriginalDaughter

/-- If every selector address gives the same positive carrier likelihood,
a carrier read does not alter the odds between the two addresses. -/
theorem carrier_does_not_identify_tag (tagA tagB carrier : ℝ)
    (hb : 0 < tagB) (hc : 0 < carrier) :
    (tagA * carrier) / (tagB * carrier) = tagA / tagB := by
  field_simp [ne_of_gt hb, ne_of_gt hc]

/-- Equal calibrated aggregate effects give equal complete joined
records for every independent carrier readout and every source weight. -/
theorem joined_completion_equivalence {I J : Type*}
    (source : I → ℝ) (carrier : I → J → ℝ)
    (aggregateA aggregateB : I → J → ℝ)
    (same : ∀ i j, aggregateA i j = aggregateB i j) :
    ∀ i j, source i * carrier i j * aggregateA i j =
      source i * carrier i j * aggregateB i j := by
  intro i j
  rw [same i j]

/-- Same ordinary receiver response after subtracting its matched
offered-turn background implies zero resolved carrier excess. -/
theorem equal_local_background (reading background : ℝ)
    (same : reading = background) : reading - background = 0 := by
  linarith

end OPH.MamenasVisser.OriginalDaughter
