import Geometry.MassShellKinematics

/- Conditional comparison in one target rest frame, c = 1.
The pulses are null, the recoiling excitation keeps its mass, and there
is no third recoil. The law-to-detector attachments are separate premises. -/
namespace OPH.C1Lorentz.JointRecoil

open OPH.C2Soldering

private theorem difference (x y : Spatial) :
    spatialNormSq (x - y) = spatialNormSq x + spatialNormSq y - 2 * spatialDot x y := by
  simp only [spatialNormSq, spatialDot, Fin.sum_univ_succ, Pi.sub_apply]
  ring

/-- Predict the energy shift from the two lightlike observations and
the final massive track in the initial target's rest frame. -/
theorem recoil (m cosine : ℝ) (incoming outgoing : FutureNullVector)
    (target : FrameHyperboloid)
    (hE : (fourMomentum m target).1 = m + incoming.1.1 - outgoing.1.1)
    (hp : (fourMomentum m target).2 = incoming.1.2 - outgoing.1.2)
    (angle : spatialDot incoming.1.2 outgoing.1.2 =
      incoming.1.1 * outgoing.1.1 * cosine) :
    m * (incoming.1.1 - outgoing.1.1) =
      incoming.1.1 * outgoing.1.1 * (1 - cosine) := by
  have shell := fourMomentum_time_sq_eq_mass_sq_add_spatial m target
  rw [hE, hp, difference, angle, ← futureNull_time_sq_eq_spatial incoming,
    ← futureNull_time_sq_eq_spatial outgoing] at shell
  linarith

/-- Periods are positive laboratory intervals per cycle on one clock.
The same energy-times-period standard must apply on both paths. -/
theorem period_shift (m c E F P R h : ℝ) (he : 0 < E) (hf : 0 < F)
    (before : E * P = h) (after : F * R = h)
    (scatter : m * (E - F) = E * F * (1 - c)) :
    m * (R - P) = h * (1 - c) := by
  apply mul_left_cancel₀ (mul_pos he hf).ne'
  linear_combination h * scatter - m * F * before + m * E * after

/-- Keep the target and clock fixed. The incident periods may differ. -/
theorem held_backscatter (m h P R U V : ℝ) (hm : 0 < m)
    (rightAngle : m * (R - P) = h * (1 - 0))
    (back : m * (V - U) = h * (1 - (-1))) :
    V - U = 2 * (R - P) := by
  apply mul_left_cancel₀ hm.ne'
  linarith

#print axioms recoil
#print axioms period_shift
#print axioms held_backscatter
end OPH.C1Lorentz.JointRecoil
