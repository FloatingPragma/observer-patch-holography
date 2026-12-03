import Geometry.MassShellKinematics
import Mathlib.Tactic.Linarith

namespace ReciprocalSeam.PhotonRecoil

/-- Observer-frame energies x,y belong to the incident and outgoing
null quanta. The spatial law of cosines gives c² times the squared
momentum transferred between directions with cosine u. A free target
initially at rest on the same mass shell is then identified if x ≠ y. -/
theorem elastic_inverse (m x y u cp2 : ℝ) (hd : x-y ≠ 0)
    (transfer : cp2 = x^2+y^2-2*x*y*u)
    (target : (m+x-y)^2 = m^2 + cp2) :
    m = x*y*(1-u)/(x-y) := by
  apply (eq_div_iff hd).2
  rw [transfer] at target
  nlinarith [target]

open OPH.C1Lorentz

/-- Attach the scalar inverse to the two OPH future-null momenta and the
mass-shell momentum of the final target. The measured cosine and the
conservation equations are explicit hypotheses in the initial rest frame. -/
theorem inverse_of_null_quanta (m u : ℝ) (i o : FutureNullVector) (f : FrameHyperboloid)
    (hd : i.1.1-o.1.1 ≠ 0)
    (energy : (fourMomentum m f).1 = m+i.1.1-o.1.1)
    (momentum : (fourMomentum m f).2 = i.1.2-o.1.2)
    (angle : spatialDot i.1.2 o.1.2 = i.1.1*o.1.1*u) :
    m = i.1.1*o.1.1*(1-u)/(i.1.1-o.1.1) := by
  have diff (v w : Spatial) : spatialNormSq (v-w) =
      spatialNormSq v + spatialNormSq w - 2 * spatialDot v w := by
    simp [spatialNormSq, spatialDot, Fin.sum_univ_succ]
    ring
  have kin := fourMomentum_time_sq_eq_mass_sq_add_spatial m f
  rw [energy, momentum] at kin
  apply elastic_inverse m i.1.1 o.1.1 u (spatialNormSq (i.1.2-o.1.2)) hd _ kin
  rw [diff, ← futureNull_time_sq_eq_spatial i, ← futureNull_time_sq_eq_spatial o, angle]
  ring

end ReciprocalSeam.PhotonRecoil
