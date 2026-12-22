import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.NeutralSignEraser

/-- Four coherent sign labels permit the attenuated difference of the
two route amplitudes. The common normalization is supplied by the detector. -/
theorem attenuated_route (a b r : ℂ) :
    (1-r) * (a+b) + (-1-r) * (-a+b) +
      (1+r) * (a-b) + (-1+r) * (-a-b) = 4 * (a-r*b) := by
  ring

/-- Genuine matching contrast is limited by the two separate fixed-partner
rate imbalances. Both rates in each pair share the same charge selection. -/
theorem matching_bound {a b c d radius : ℝ}
    (firstPair : |a - c| ≤ radius * (a+c))
    (secondPair : |d - b| ≤ radius * (d+b)) :
    |a + d - b - c| ≤ radius * (a+b+c+d) := by
  calc
    |a+d-b-c| = |(a-c)+(d-b)| := by
      congr 1
      ring
    _ ≤ |a-c| + |d-b| := abs_add_le _ _
    _ ≤ radius*(a+c) + radius*(d+b) := add_le_add firstPair secondPair
    _ = radius*(a+b+c+d) := by ring

end OPH.MamenasVisser.NeutralSignEraser
