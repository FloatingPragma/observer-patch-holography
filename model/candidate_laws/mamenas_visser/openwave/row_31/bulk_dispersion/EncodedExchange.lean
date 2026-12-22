import Mathlib

namespace OPH.MamenasVisser.BulkOrbital

/-- The bilinear identity for two arbitrary input amplitudes and their
dual amplitudes. In the complex probability calculation the latter are
complex conjugates; all ordinary orbit rotation coefficients are real. -/
theorem encodedPair_preserves_pairing {K : Type*} [CommRing K]
    (c s x y u v : K) (h : c*c + s*s = 1) :
    (c*x-s*y)*(c*u-s*v) + (s*x+c*y)*(s*u+c*v) = x*u+y*v := by
  calc
    _ = (c*c+s*s)*(x*u+y*v) := by ring
    _ = _ := by rw [h, one_mul]

/-- The real part and the imaginary part of a complex preparation each
obey the same real identity. The physical three signed filters supply 1/8
in amplitude, including the vacuum word. -/
theorem granted_real_mass (c s b x y : ℝ) (h : c*c+s*s = 1) :
    (b/8)^2 + ((c*x-s*y)/8)^2 + ((s*x+c*y)/8)^2
      = (b^2+x^2+y^2)/64 := by
  have z := encodedPair_preserves_pairing c s x y x y h
  nlinarith [z]

/-- The first sharp odd/even code pair has two orthogonal adjacent output
positions. After the standard local phase plates the odd graph vector
alone acquires the complex factor z; the uniform pair remains unchanged. -/
theorem graph_odd_and_even (z x : ℂ) :
    ((1 + (z-1)/2)*x + ((1-z)/2)*x = x) ∧
    ((1 + (z-1)/2)*x + ((1-z)/2)*(-x) = z*x) := by
  constructor <;> ring

/-- A coordinate relation for the measured odd-effect weight p itself.
The free imaginary contrast is linear in p on any graph or source-free
choice of eigenvector. -/
theorem mean_clock_im (z : ℂ) (p : ℝ) :
    (1 + (z - 1) * (p : ℂ)).im = z.im*p := by
  simp [Complex.mul_im]

end OPH.MamenasVisser.BulkOrbital
