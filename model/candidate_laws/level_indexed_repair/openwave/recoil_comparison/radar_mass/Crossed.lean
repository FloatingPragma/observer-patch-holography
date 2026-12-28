import Mathlib

namespace OPH.CrossedRadar

/-- Direct recoil at B and a second recoil there after reversal at A share a
target mass and incident preparation. Their difference measures the incident
minus light-cone component, with no equality of A and B masses. -/
theorem deficit {m U V d x s : ℝ} (hm : 0 < m) (hV : 0 ≤ V)
    (hd : 1 < d) (direct : x * (m + V) = m + U)
    (returned : s * (m + d * V) = m + U / d) :
    1 + (x-1)/d - s = (d-1)*(s+1/d)*(V/(m+V)) := by
  have hd0 : d ≠ 0 := by linarith
  have hm0 : m + V ≠ 0 := by linarith
  field_simp [hd0] at returned
  field_simp [hd0, hm0]
  nlinarith [direct, returned]

/-- Equality with the directly calibrated null prediction decides whether the
minus component vanishes. The same sign survives multiplication by positive U. -/
theorem zero_residual {d s k z : ℝ} (hd : 1 < d) (hs : 0 < s)
    (model : z = (d-1)*(s+1/d)*k) : z = 0 ↔ k = 0 := by
  rw [model]
  have hp : 0 < (d-1)*(s+1/d) := by
    have h1 : 0 < d-1 := by linarith
    have h2 : 0 < 1/d := by positivity
    positivity
  exact mul_eq_zero.trans (or_iff_right (ne_of_gt hp))

/-- Reconstruct both light-cone components relative to B's rest energy. -/
theorem components {m U V x k : ℝ} (hm : 0 < m) (hV : 0 ≤ V)
    (hk : k * (m + V) = V) (direct : x * (m + V) = m + U) :
    (1-k)*V = m*k ∧ (1-k)*U = m*(x-1+k) := by
  have hpos : m+V ≠ 0 := by linarith
  constructor
  · nlinarith [hk]
  · apply mul_right_cancel₀ hpos
    linear_combination -m * direct - (m+U) * hk

end OPH.CrossedRadar
