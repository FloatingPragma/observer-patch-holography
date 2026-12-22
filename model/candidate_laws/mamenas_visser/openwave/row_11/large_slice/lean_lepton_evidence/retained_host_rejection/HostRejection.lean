import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.HostRejection

/-- A reader orthogonal to the host removes the identity route. -/
theorem tagged_component {R : Type*} [CommRing R]
    (a zero s t : R) (blank : zero = 0) :
    t * (zero + s * a) = t * s * a := by simp [blank, mul_assoc]

/-- Recording the two signs leaves the same acceptance for each sign pair. -/
theorem tagged_probability (u v s t : ℝ) (hs : s ^ 2 = 1) (ht : t ^ 2 = 1) :
    (s * t * u / 4) ^ 2 + (s * t * v / 4) ^ 2 = (u ^ 2 + v ^ 2) / 16 := by
  simp only [div_pow, mul_pow, hs, ht, one_mul]
  ring

/-- In the accepted plane, conjugate sum and difference readers retain
the source cross term on every sign pair. -/
theorem signed_quadrature (u v s t : ℝ) (hs : s ^ 2 = 1) (ht : t ^ 2 = 1) :
    ((s * t * (u + v) / 4) ^ 2 - (s * t * (u - v) / 4) ^ 2) / 2 = u * v / 8 := by
  simp only [div_pow, mul_pow, hs, ht, one_mul]
  ring

end OPH.MamenasVisser.HostRejection
