import Mathlib

namespace OPH.MamenasVisser.GatewayNativeParity

/-- Imaginary part of the overlap in the common marked-first detector chart. -/
def signedSine (ar ai br bi : ℝ) : ℝ := ar * bi - ai * br

/-- A real combination of identity and exchange scales the signed detector component.
    Independent internal components can be summed after applying this identity. -/
theorem detector_factor (a b ar ai br bi : ℝ) :
    signedSine (a*ar+b*br) (a*ai+b*bi) (a*br+b*ar) (a*bi+b*ai) =
      (a^2-b^2)*signedSine ar ai br bi := by
  unfold signedSine
  ring

/-- A resolved parity permits no signed component, for either sign. -/
theorem resolved_parity (a ar ai br bi : ℝ) (s : ℝ) (sign : s^2 = 1) :
    signedSine (a*ar+s*a*br) (a*ai+s*a*bi) (a*br+s*a*ar) (a*bi+s*a*ai) = 0 := by
  rw [detector_factor]
  rw [mul_pow, sign, one_mul, sub_self, zero_mul]

/-- Rebooking a record of definite parity gives zero on the opposite sign. -/
theorem repeat_excludes_other (s u v : ℝ) (sign : s^2 = 1) (parity : u = s*v) :
    (v-s*u)/2 = 0 := by
  rw [parity, ← mul_assoc, ← pow_two, sign, one_mul, sub_self, zero_div]

/-- The two square-root pointer amplitudes determine the pooled signed response. -/
theorem weak_pointer (high low : ℝ) :
    2*(((high+low)/2)^2-((high-low)/2)^2) = 2*high*low := by ring

end OPH.MamenasVisser.GatewayNativeParity
