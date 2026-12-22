import Mathlib

namespace OPH.MamenasVisser.RecoilEndpoint

/-- Zero and first reciprocal momenta at the same sharp energy exclude every
single massive or massless ordinary shell with positive momentum scale. -/
theorem flat_energy_two_momenta (E m u : ℝ) (nonzero : 0 < u)
    (zero_mode : E^2 = m^2) (moving_mode : E^2 = m^2 + u^2) : False := by
  nlinarith [sq_pos_of_pos nonzero]

/-- An empirical energy enclosure gives an upper bound on the hypothesized
momentum conversion, including any uncertainty on each endpoint. -/
theorem endpoint_scale (m e0 ek a b k u : ℝ) (low : 0 ≤ 1 - a) (ground : 1-a ≤ e0)
    (nonneg : 0 ≤ ek) (raised : ek ≤ 1+b)
    (s0 : e0^2 = m^2) (sk : ek^2 = m^2+(k*u)^2) :
    (k*u)^2 ≤ (1+b)^2-(1-a)^2 := by
  have h0 := sq_le_sq' (by linarith : -(e0) ≤ 1-a) ground
  have hk := sq_le_sq' (by linarith : -(1+b) ≤ ek) raised
  linarith

/-- The standard two-body rest-frame endpoint requires the actual total
daughter energy and momentum in the same conserved four-momentum balance. -/
theorem rest_frame_missing_mass (parent daughter daughterEnergy p2 missingMass : ℝ)
    (daughter_shell : daughterEnergy^2 = daughter^2 + p2)
    (neutral_shell : missingMass^2 = (parent-daughterEnergy)^2-p2) :
    missingMass^2 = parent^2+daughter^2-2*parent*daughterEnergy := by
  nlinarith

end OPH.MamenasVisser.RecoilEndpoint
