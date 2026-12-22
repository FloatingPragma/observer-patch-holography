import Mathlib.Tactic

namespace OPH.MamenasVisser.ColourFactor

/-- In an eigenbasis of a traceless Hermitian colour kick, commutation on
    a matrix unit has eigenvalue xi-xj. The singlet contributes zero. -/
theorem avg_response (x y z : ℝ) (h : x+y+z=0) :
    (2*((x-y)^2+(x-z)^2+(y-z)^2))/8 =
      (9/4)*((x^2+y^2+z^2)/3) := by
  obtain rfl : z = -(x+y) := by linarith
  ring

/-- The restricted real menu has the same mean as the isotropic octet. -/
theorem octet_ambiguity :
    ((3*1+5*3)/8 : ℝ) = 9/4 ∧ ((3*(9/4)+5*(9/4))/8 : ℝ) = 9/4 := by norm_num

end OPH.MamenasVisser.ColourFactor
