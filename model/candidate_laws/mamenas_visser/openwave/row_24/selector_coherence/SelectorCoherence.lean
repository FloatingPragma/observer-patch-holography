import Mathlib.Tactic

namespace OPH.MamenasVisser.SelectorCoherence

/-- The difference between the two interference outcomes of a matched
arrival keeps the original signed cross-reading at the herald weight. -/
theorem preserved_signed_reading (diagonal cross p₁ p₂ : ℝ) :
    p₁ * p₂ * ((diagonal + cross) / 2) -
      p₁ * p₂ * ((diagonal - cross) / 2) = p₁ * p₂ * cross := by ring

/-- Copying the two address labels removes the interference contribution
while the summed probability remains available to the same observers. -/
theorem copied_address_reading (diagonal cross herald : ℝ) :
    herald * ((diagonal + cross) / 2) + herald * ((diagonal - cross) / 2)
      = herald * (diagonal / 2) + herald * (diagonal / 2) := by ring

/-- A common signed read cannot distinguish two completions on which
both calibrated quadrature effects agree. -/
theorem equal_signed_effects {plusA minusA plusB minusB : ℝ}
    (hp : plusA = plusB) (hm : minusA = minusB) :
    plusA - minusA = plusB - minusB := by rw [hp, hm]

end OPH.MamenasVisser.SelectorCoherence
