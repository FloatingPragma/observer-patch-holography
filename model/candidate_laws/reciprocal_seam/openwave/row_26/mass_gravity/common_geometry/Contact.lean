import Mathlib.Tactic.Ring

namespace OPH.Consensus.LoadContact

/-- Two vacancies remove one load unit at their respective ends of the same
contact. Local source and probe offsets can have any additive energies. -/
def energy (k a b ref x y : ℚ) := ref + a*x + b*y + k*(x-y)^2

/-- The mixed difference measured by comparing source detunings is exactly
the mixed difference measured by comparing probe detunings. -/
theorem reciprocal (ll lr rl rr : ℚ) :
    (ll-rl)-(lr-rr) = (ll-lr)-(rl-rr) := by ring

/-- Withdrawing the load contact while the probe is outside shifts the source
detuning by minus k. Twice that independently measured shift predicts the
joint interaction when the probe is free to arrive. -/
theorem from_source_switch (k a b ref : ℚ) :
    (energy k a b ref 1 1 - energy k a b ref 0 1) -
    (energy k a b ref 1 0 - energy k a b ref 0 0) =
    2 * ((energy 0 a b ref 1 0 - energy 0 a b ref 0 0) -
      (energy k a b ref 1 0 - energy k a b ref 0 0)) := by
  unfold energy
  ring

end OPH.Consensus.LoadContact
