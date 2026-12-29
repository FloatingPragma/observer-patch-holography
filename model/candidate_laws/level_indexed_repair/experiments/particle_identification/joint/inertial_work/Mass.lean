import Mathlib.Tactic

namespace ObserverInertia

/-- Rest energy (in the common work unit) from two kinetic readings at momenta
of magnitude p and 2p. The unknown squared momentum scale cancels. -/
theorem restEnergy (M K H s : ℝ) (first : K^2 + 2*M*K = s)
    (second : H^2 + 2*M*H = 4*s) (resolved : 4*K ≠ H) :
    M = (H^2 - 4*K^2) / (2*(4*K-H)) := by
  have den : 2*(4*K-H) ≠ 0 := mul_ne_zero (by norm_num) (sub_ne_zero.mpr resolved)
  apply (eq_div_iff den).2
  linarith [first, second]

/-- Equal total energies after opposed pushes establish zero momentum projection
on that independently calibrated push axis. base includes the transverse terms. -/
theorem restProjection (base projection step E : ℝ) (h : step ≠ 0)
    (plus : E^2 = base + (projection + step)^2)
    (minus : E^2 = base + (projection - step)^2) : projection = 0 := by
  have prod : projection * step = 0 := by nlinarith [plus, minus]
  exact (mul_eq_zero.mp prod).resolve_right h

/-- An exact twofold work increase under doubled momentum has no positive
rest energy on the massive relativistic dispersion relation. -/
theorem linearWork (M K s : ℝ) (positive : 0 < K)
    (one : K^2 + 2*M*K = s) (two : (2*K)^2 + 2*M*(2*K) = 4*s) :
    M = 0 := by
  have h : M*K = 0 := by nlinarith [one,two]
  exact (mul_eq_zero.mp h).resolve_right (ne_of_gt positive)

/-- Two unchanged masses traversing the same speed interval can be compared
using work alone. d is their common change in Lorentz factor. -/
theorem matchedCoastRatio (M N d W V : ℝ) (other : N ≠ 0) (change : d ≠ 0)
    (first : W = M * d) (second : V = N * d) : W / V = M / N := by
  rw [first, second]
  field_simp

/-- A measurement on a second interval can check the first mass ratio. -/
theorem secondCoastInterval (M N d e : ℝ) :
    (M*d)*(N*e) = (N*d)*(M*e) := by ring

end ObserverInertia
