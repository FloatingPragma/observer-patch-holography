import Mathlib.Tactic
import Mathlib.Data.Matrix.Basic

namespace OPH.MamenasVisser.MaterialClock

/-- In a sharp triplet the native Kraus branch is conjugation by a unitary.
    A one-time read of a scalar density therefore has a stationary law. -/
theorem scalar_density_fixed {n : Type*} [Fintype n] [DecidableEq n]
    (R S : Matrix n n ℂ) (inverse : R * S = 1) (t : ℂ) :
    R * (t • (1 : Matrix n n ℂ)) * S = t • 1 := by
  simp [inverse]

/-- If the endpoints have squared radius q and dot product d, an edge
    of length two fixes equality of the squared sum and cross lengths. -/
theorem sum_cross_lengths (q d : ℝ) (edge : 2*q - 2*d = 4) :
    q^2 - d^2 = 2*q + 2*d := by
  have hd : q - d = 2 := by linarith
  calc
    q^2 - d^2 = (q-d)*(q+d) := by ring
    _ = 2*q + 2*d := by rw [hd]; ring

/-- The gap on opposite-sector tracial and pure hosts has a universal
    squared ratio on either triplet of the coordinate cell. -/
theorem two_host_ratio (k uniform sharp : ℝ)
    (hu : uniform^2 = k * (2/3) * (4 + 2/3))
    (hs : sharp^2 = k * (4/3) * (4 + 4/3)) :
    7 * sharp^2 = 16 * uniform^2 := by
  linear_combination 7*hs - 16*hu

/-- The excess summed launch mismatch doubles on replacing the tracial
    host by a pure one. A nonzero clock with this squared ratio cannot. -/
theorem excludes_linear_mismatch (uniform sharp : ℝ) (positive : 0 < uniform)
    (ratio : 7 * sharp^2 = 16 * uniform^2) : sharp ≠ 2 * uniform := by
  rintro rfl
  nlinarith [sq_pos_of_pos positive]

end OPH.MamenasVisser.MaterialClock
