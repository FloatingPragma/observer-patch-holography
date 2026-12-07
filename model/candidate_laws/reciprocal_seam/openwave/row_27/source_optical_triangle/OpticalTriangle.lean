import Mathlib

namespace OPH.ReciprocalSeam.OpticalTriangle

/-- The spatial conformal factor divided by the fitted proper lapse supplies
the optical length scale on the stated static fluid branch. -/
theorem optical_factor (C k p u : ℝ) (spatial : 1+k*u ≠ 0)
    (lapse : 1+p*u ≠ 0) :
    (C/(1+k*u)) / ((1+p*u)/(1+k*u)) = C/(1+p*u) := by
  field_simp

/-- A normalized ratio of two supported clocks determines the optical
stereographic parameter when the measured radii are nondegenerate. -/
theorem parameter_from_two_clocks (p s n t : ℝ)
    (observed : t*(1+p*s) = 1+p*n) (separated : n-t*s ≠ 0) :
    p = (t-1)/(n-t*s) := by
  field_simp
  nlinarith

/-- Symmetric per-arm error needed for equal observed durations to realize an
unequal physical range ratio. The candidate upper bound is less than one. -/
theorem minimum_duration_error (t δ q near held : ℝ) (denom : 0 < 1+q)
    (positive : 0 ≤ q) (hn : near ≤ t+δ) (hh : t-δ ≤ held)
    (branch : held ≤ q*near) : t*(1-q)/(1+q) ≤ δ := by
  apply (div_le_iff₀ denom).mpr
  have h := mul_le_mul_of_nonneg_left hn positive
  nlinarith

end OPH.ReciprocalSeam.OpticalTriangle
