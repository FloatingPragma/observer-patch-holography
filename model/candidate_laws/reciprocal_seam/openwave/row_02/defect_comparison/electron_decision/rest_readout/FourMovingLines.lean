import Mathlib

namespace ReciprocalSeam.FourMovingLines

/-- Subtract two shell readings to remove both the rest square and any
unobserved frequency origin from the measured frequency increment. -/
theorem difference_shell (E gap m2 c2 p q : ℝ)
    (first : E^2 = m2 + c2 * p^2)
    (second : (E + gap)^2 = m2 + c2 * q^2) :
    2*E*gap + gap^2 = c2*(q^2-p^2) := by
  linear_combination second - first

/-- On the 24-port guide the modes numbered 2,4,6,8 have cosines
sqrt(3)/2,1/2,0,−1/2. The coefficient c2 absorbs the unknown positive
momentum and clock scales. The unknown additive energy origin is in x.
Even allowing arbitrary real m2 and c2 cannot fit all four records. -/
theorem four_guide_lines (x m2 c2 : ℝ)
    (atTwo : (x - (Real.sqrt 3 - 1)/2)^2 = m2 + 4*c2)
    (atFour : x^2 = m2 + 16*c2)
    (atSix : (x+1/2)^2 = m2 + 36*c2)
    (atEight : (x+1)^2 = m2 + 64*c2) : False := by
  have slope : c2 = 1/16 := by linear_combination -(atEight - 2*atSix + atFour)/8
  have loc : x = 1 := by linear_combination atSix - atFour + 20*slope
  have mass : m2 = 0 := by rw [slope,loc] at atFour; linarith
  rw [loc,slope,mass] at atTwo
  have square := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have value : Real.sqrt 3 = 11/6 := by nlinarith [atTwo, square]
  rw [value] at square
  norm_num at square

theorem surveyed_angles :
    Real.cos (2*Real.pi*2/24) = Real.sqrt 3/2 ∧
    Real.cos (2*Real.pi*4/24) = 1/2 ∧
    Real.cos (2*Real.pi*6/24) = 0 ∧
    Real.cos (2*Real.pi*8/24) = -1/2 := by
  rw [show 2*Real.pi*2/24 = Real.pi/6 by ring,
      show 2*Real.pi*4/24 = Real.pi/3 by ring,
      show 2*Real.pi*6/24 = Real.pi/2 by ring,
      show 2*Real.pi*8/24 = Real.pi-Real.pi/3 by ring,
      Real.cos_pi_div_six, Real.cos_pi_div_three, Real.cos_pi_div_two,
      Real.cos_pi_sub, Real.cos_pi_div_three]
  norm_num

end ReciprocalSeam.FourMovingLines
