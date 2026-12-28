import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace CapturedTarget

/-- The incident and outgoing projectile share one mass shell. The target
starts at rest on its own mass shell and gains kinetic energy T. The same
four-momentum transfer is subtracted from the projectile and added to the
target. Here d is the spatial dot product of incident and recoil momenta. -/
theorem recoil_dot {E M T p2 k2 d : ℝ}
    (target : (M + T)^2 - k2 = M^2)
    (projectile : (E - T)^2 - (p2 - 2*d + k2) = E^2 - p2) :
    d = (E + M)*T := by
  nlinarith only [target, projectile]

/-- A nonzero recoil momentum squared excludes a transverse or backward
target in such an elastic event for any positive rest energy. -/
theorem forward_recoil {E M T p2 k2 d : ℝ} (hE : 0 < E) (hM : 0 < M)
    (hT : 0 ≤ T) (hk : 0 < k2) (target : (M + T)^2 - k2 = M^2)
    (projectile : (E - T)^2 - (p2 - 2*d + k2) = E^2 - p2) :
    0 < d := by
  have hTpos : 0 < T := by
    rcases eq_or_lt_of_le hT with h | h
    · rw [← h] at target
      simp at target
      linarith
    · exact h
  rw [recoil_dot target projectile]
  exact mul_pos (add_pos hE hM) hTpos

end CapturedTarget
