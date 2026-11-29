import Mathlib.Tactic

namespace OPH.MamenasVisser.ProductRecords

/-- Splitting an unobserved energy record into two orthogonal product labels
    preserves every reader which retains only their total energy. -/
theorem unresolved_energy_split (E : ℝ) (meter : ℝ → ℝ) :
    meter (E / 2 + E / 2) = meter E := by congr 1; ring

/-- Total electric neutrality does not force neutral individual products. -/
theorem charged_pair_total (q : ℝ) : q + (-q) = 0 := by ring

/-- An energy and signed-momentum enclosure gives a rest-mass bound if the
    same product satisfies the independently established mass-shell relation. -/
theorem mass_bound {E p m Emax pmin : ℝ}
    (shell : m^2 = E^2 - p^2) (hE : 0 ≤ E) (hmax : E ≤ Emax)
    (hp : pmin^2 ≤ p^2) : m^2 ≤ Emax^2 - pmin^2 := by
  have hsq : E^2 ≤ Emax^2 := sq_le_sq₀ hE (le_trans hE hmax) |>.mpr hmax
  nlinarith

/-- Observing only positive energy permits a product at rest with that entire
    energy as its mass, hence supplies no small-mass conclusion. -/
theorem heavy_completion (E : ℝ) : E^2 = E^2 - (0 : ℝ)^2 := by ring

end OPH.MamenasVisser.ProductRecords
