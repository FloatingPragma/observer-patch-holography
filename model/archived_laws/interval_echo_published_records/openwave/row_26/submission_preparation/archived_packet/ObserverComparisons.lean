import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

namespace OPH.DustReleasePacket

/-- Outside the enrolled source, a constant spherical mass length and the
    freely falling wrist-clock response fix the initial inward acceleration. -/
theorem release_from_spherical_mass {w : ℝ → ℝ} {R w' μ a : ℝ} (radius : R ≠ 0)
    (mass : R * w R = 2 * μ) (drift : HasDerivAt w w' R)
    (exterior : HasDerivAt (fun r : ℝ => r * w r) 0 R)
    (wrist : 2*a = w') : a = -μ / R^2 := by
  have h := ((hasDerivAt_id R).mul drift).unique exterior
  change 1 * w R + R * w' = 0 at h
  field_simp [radius]
  nlinarith [congrArg (fun v : ℝ => R * v) h, congrArg (fun v : ℝ => R^2 * v) wrist]

end OPH.DustReleasePacket
