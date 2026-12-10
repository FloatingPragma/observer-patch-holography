import Mathlib.Tactic

namespace OPH.ComptonWeighing

/-- R is the target's rest energy in the laboratory frame before scattering.
I and O are independently calibrated photon energies. u is the measured
cosine of the angle between the photons. Pc2 is the squared outgoing
target momentum times c squared. The photon momentum balance, elastic
mass shell, target initially at rest and no third energy sink are physical
hypotheses on the same event and frame. -/
theorem rest_energy (R I O u Pc2 : ℝ) (loss : I ≠ O)
    (momentum : Pc2 = I^2 + O^2 - 2*I*O*u)
    (energy : (R + I - O)^2 = R^2 + Pc2) :
    R = I*O*(1-u)/(I-O) := by
  apply (eq_div_iff (sub_ne_zero.mpr loss)).2
  nlinarith [momentum, energy]

/-- At another angle the same hypotheses and a previously weighed R fix
one outgoing detector energy, provided the denominator is nonzero. -/
theorem held_energy (R I O u Pc2 : ℝ)
    (positive : R + I*(1-u) ≠ 0)
    (momentum : Pc2 = I^2 + O^2 - 2*I*O*u)
    (energy : (R + I - O)^2 = R^2 + Pc2) :
    O = R*I/(R + I*(1-u)) := by
  apply (eq_div_iff positive).2
  nlinarith [momentum, energy]

end OPH.ComptonWeighing
