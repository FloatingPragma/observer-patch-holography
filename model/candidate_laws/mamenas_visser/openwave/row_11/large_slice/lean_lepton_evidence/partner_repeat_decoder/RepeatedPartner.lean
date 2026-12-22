import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.RepeatedPartner

/-- Multiplication by the final comparison sign interchanges the
amplitudes for keeping or exchanging the endpoint address. -/
theorem exchanged_amplitude (s t a b : ℂ) (ht : t * t = 1) :
    t * (a + (s * t) * b) = t * a + s * b := by
  rw [mul_add, ← mul_assoc, mul_left_comm t s, ht, mul_one]

/-- Reading either sharp charge order gives the same branch weight at
a fixed sign word. -/
theorem exchanged_weight (s t a b : ℂ) (ht : t * t = 1) (hunit : Complex.normSq t = 1) :
    Complex.normSq (t * a + s * b) = Complex.normSq (a + (s * t) * b) := by
  rw [← exchanged_amplitude s t a b ht, Complex.normSq_mul, hunit, one_mul]

end OPH.MamenasVisser.RepeatedPartner
