import Mathlib.Tactic

namespace OPH.MamenasVisser.HeldOrientedLenderSource

/-- Conjugating the independently oriented source reverses the probe-even
signed mean when global conjugation exchanges the two probe preparations. -/
theorem oriented_background_reverses (low high : ℂ) :
    (((starRingEnd ℂ) high).im + ((starRingEnd ℂ) low).im) / 2
      = -((low.im + high.im) / 2) := by
  simp
  ring

/-- A terminal scalar phase changes the orientation of a coherence while
preserving its magnitude. -/
theorem terminal_scalar_preserves_fringe (phase amplitude : ℂ)
    (unit : ‖phase‖ = 1) : ‖phase * amplitude‖ = ‖amplitude‖ := by
  rw [norm_mul, unit, one_mul]

/-- The terminal scalar also preserves accepted weight on the two
resolved alternatives. A resolved change excludes this representation. -/
theorem terminal_scalar_preserves_acceptance (phase left right : ℂ)
    (unit : ‖phase‖ = 1) :
    ‖left‖ ^ 2 + ‖phase * right‖ ^ 2 = ‖left‖ ^ 2 + ‖right‖ ^ 2 := by
  rw [terminal_scalar_preserves_fringe phase right unit]

/-- A single terminal phase must have one response on two probes.
The cross product states this without dividing by small visibilities. -/
theorem two_probes_same_scalar (phase beforeA beforeB afterA afterB : ℂ)
    (a : afterA = phase * beforeA) (b : afterB = phase * beforeB) :
    afterA * beforeB = afterB * beforeA := by
  rw [a, b]
  ring

/-- A common spectral refund cannot remove an earlier orbital increment. -/
theorem spectral_increment_after_exchange (beginning held returned : ℝ)
    (refund : returned = held) : returned - beginning = held - beginning := by
  rw [refund]

end OPH.MamenasVisser.HeldOrientedLenderSource
