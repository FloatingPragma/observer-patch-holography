import Mathlib.Data.Real.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace ReciprocalSeam.OW23.SpatialPair

/-- A local two-word electric comparison has full inclusive strength.
The squared mean loses exactly the squared extent times the profile difference. -/
theorem two_site (l r p : ℝ) :
    (1-p)*l^2 + p*r^2 - ((1-p)*l + p*r)^2 =
       p*(1-p)*(l-r)^2 := by
  ring

/-- The mean squared separation of two independent draws in bond units
is twice the squared rms radius. -/
theorem radius (p : ℝ) :
    ((1-p)*p + p*(1-p)) / 2 = p*(1-p) := by
  ring

/-- The sum over all bonds of the pair numerator equals a quarter of
the norm plus twice the neighbour product. Normalize by the sharp power. -/
theorem bond_factor (norm cross slope : ℝ) (hne : norm ≠ 0)
    (cal : 2 * cross = slope * norm) :
    ((norm + 2*cross)/4) / (norm/2) = (1+slope)/2 := by
  rw [cal]
  field_simp
  ring

/-- The charge assignment can also be recovered from one exterior
receiver with distinct calibrated endpoint responses. -/
theorem outside (u a b p : ℂ) (h : u = (1-p)*a + p*b) (hr : b ≠ a) :
    (u-a)/(b-a) = p := by
  rw [h]
  apply (div_eq_iff (sub_ne_zero.mpr hr)).2
  ring

/-- The measured blank probability b fixes the blank share of the
second moment. Apply the same two-word analyser to the signed work l,r.
Setting b to one half gives an unresolved pointer, setting it to one
gives exactly the squared mean. -/
theorem blank (l r b : ℝ) :
    (l^2 + r^2 + 2*l*r*(2*b-1))/4 =
    (l^2 + r^2)/4 + (2*b-1)*(((l+r)/2)^2 - (l^2 + r^2)/4) := by
  ring

/-- Summing the blank and both surviving words removes the phase term. -/
theorem inclusive (l r z : ℝ) :
    (l^2 + r^2 + 2*l*r*z)/4 + 2*((l^2 + r^2 - 2*l*r*z)/8) =
    (l^2 + r^2)/2 := by
  ring

end ReciprocalSeam.OW23.SpatialPair
