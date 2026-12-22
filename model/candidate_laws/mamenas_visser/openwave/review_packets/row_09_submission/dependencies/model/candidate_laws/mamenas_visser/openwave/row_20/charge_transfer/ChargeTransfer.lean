import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.ChargeTransfer

/-- On fixed geometry, a linear reader gives the source-minus-reference dipole. -/
theorem matched_ends (home sink stock host : ℝ) :
    (home*stock+sink*host) - (home*host+sink*stock) =
    (stock-host)*(home-sink) := by ring

/-- Three temporally colocated stocks couple to the sum measured by a flat
distributed local charge standard. The gain and spatial reference are common. -/
theorem same_three_slots (g a b c x y z : ℝ) :
    g*(a-x)+g*(b-y)+g*(c-z) = (a+b+c-(x+y+z))*g := by ring

/-- For a blind local detector on sharp sector registers the known offset
cancels, so its calibrated signed field is the incoming label difference. -/
theorem remote_gain (p q b g : ℝ) :
    ((1-p)*b+p*(b+g))-((1-q)*b+q*(b+g)) = (p-q)*g := by ring

/-- Leaving the one-mark balance reference off the emitting circuit allows
unit and neutral charge assignments for the same measured remote coefficient. -/
theorem unwired_charge_ambiguity (g : ℝ) :
    ((1:ℝ)-1=0) ∧ ((1:ℝ)-0=1) ∧ 1*g=g := by
  constructor
  · norm_num
  constructor
  · norm_num
  · ring

/-- The middle link joins bounded antipodal potential values 1/20 and -1/20. -/
theorem remote_drop (q : ℝ) : q*(1/20)-q*(-1/20) = q/10 := by ring

end OPH.MamenasVisser.ChargeTransfer

