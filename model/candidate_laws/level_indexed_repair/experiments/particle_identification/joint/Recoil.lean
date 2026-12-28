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

/-- In the target rest frame, the recoil bearing supplies its forward
component divided by the magnitude of its transverse component. In units
c = 1, the incoming ray has only a forward component. The outgoing ray
has components F * cosine and F * sine. The angular readout x is formed
from the two bearings alone. Exclude both collinear singularities. -/
theorem bearing_readout (m E F cosine sine slope x : ℝ)
    (hF : 0 < F) (hc : cosine < 1) (_hs : 0 < sine)
    (projection : slope * (F * sine) = E - F * cosine)
    (reading : (x + 1) * (1 - cosine) = slope * sine)
    (scatter : m * (E - F) = E * F * (1 - cosine)) :
    m * x = E := by
  have eq : ((m * x - E) * (1 - cosine)) * F = 0 := by
    linear_combination m * projection + m * F * reading + scatter
  have inner := (mul_eq_zero.mp eq).resolve_right hF.ne'
  exact sub_eq_zero.mp ((mul_eq_zero.mp inner).resolve_right (sub_pos.mpr hc).ne')

/-- Two separately reproducible incident energies on two independently
identified targets. Three angular readings predict the fourth wherever
the first reading is positive. No clock unit enters the product. -/
theorem held_bearing (a b E H x y u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (ax : a * x = E) (by_ : b * y = E)
    (au : a * u = H) (bv : b * v = H) : x * v = y * u := by
  apply mul_left_cancel₀ (mul_pos ha hb).ne'
  calc
    a * b * (x * v) = (a * x) * (b * v) := by ring
    _ = (b * y) * (a * u) := by rw [ax, bv, by_, au]
    _ = a * b * (y * u) := by ring

#print axioms bearing_readout
#print axioms held_bearing
#print axioms recoil
#print axioms period_shift
#print axioms held_backscatter
end OPH.C1Lorentz.JointRecoil
