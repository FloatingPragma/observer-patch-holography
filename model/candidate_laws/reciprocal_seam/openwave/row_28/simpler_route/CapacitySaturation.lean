import ObserverPatchHolography.EinsteinBranch.ObservedSphere

/-! What an upper capacity bound can and cannot fix on the de Sitter branch.
This comparison assumes both entropies concern the same effective horizon.
It neither proves a bound for a native reader nor assumes that it saturates.
-/

namespace OPH.OW28

theorem amplitude_bound_and_saturation {actual screen amplitude : ℝ}
    (hActual : 0 < actual) (hBound : actual ≤ screen)
    (hVacuum : amplitude = 3 * Real.pi / actual) :
    3 * Real.pi / screen ≤ amplitude ∧
      (amplitude = 3 * Real.pi / screen ↔ actual = screen) := by
  have hNum : 0 < 3 * Real.pi := by positivity
  rw [hVacuum]
  constructor
  · exact div_le_div_of_nonneg_left hNum.le hActual hBound
  · constructor
    · intro he
      by_contra hne
      have hs : actual < screen := lt_of_le_of_ne hBound hne
      have hh := div_lt_div_of_pos_left hNum hActual hs
      exact (ne_of_lt hh) he.symm
    · intro he
      rw [he]

end OPH.OW28
