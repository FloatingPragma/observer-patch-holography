import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.PairedDeflection

/-- Compare two preparations at two outlets. Under the same incident
momentum in each preparation across settings, and the same impulse in each
setting across preparations, the common difference lies on both output
lines. Use any projection in which the lines have nonzero determinant. -/
theorem two_directions {x y a b c d s t : ℝ}
    (hx : x = s*a) (hy : y = s*b) (kx : x = t*c) (ky : y = t*d)
    (apart : a*d-b*c ≠ 0) : s = 0 := by
  have h : s*(a*d-b*c) = 0 := by
    calc
      s*(a*d-b*c) = x*d-y*c := by rw [hx,hy]; ring
      _ = 0 := by rw [kx,ky]; ring
  exact (mul_eq_zero.mp h).resolve_right apart

/-- Any one local scalar assigned to both preparations must obey this
bound if the normalized unaccounted momentum in both releases is at most e. -/
theorem one_reading {p q z e : ℝ} (em : 0 ≤ 1-e) (ep : 0 ≤ 1+e)
    (high : (1-e)*p ≤ (1+e)*z) (low : (1-e)*z ≤ (1+e)*q) :
    (1-e)^2*p ≤ (1+e)^2*q := by
  calc
    (1-e)^2*p = (1-e)*((1-e)*p) := by ring
    _ ≤ (1-e)*((1+e)*z) := mul_le_mul_of_nonneg_left high em
    _ = (1+e)*((1-e)*z) := by ring
    _ ≤ (1+e)*((1+e)*q) := mul_le_mul_of_nonneg_left low ep
    _ = (1+e)^2*q := by ring

end OPH.PairedDeflection
