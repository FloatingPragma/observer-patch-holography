import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar cancellations for the mixed variation of the area of a two-sphere.
The geometric hypotheses, smooth extensions and detector calibration
are separate from this algebra. -/

namespace Opposed

/-- Eliminate the normal second fundamental forms and curvature contractions.
P is the scalar product of the two null shapes. Q is their trace product.
L contains differential and normal connection terms. -/
theorem density {X K P Q Y Λ L f d : ℝ}
    (gauss : K = X + P - Q) (vacuum : X + Y = Λ)
    (variation : d = L + f*(P-Y) - f*Q) :
    d = L + f*(K-Λ) := by
  rw [variation, gauss, ← vacuum]
  ring

/-- Balanced probes recover the response even for unequal directed entries.
Each input equals its share p, up to a correction annihilated by its reader. -/
theorem two_terms {p q x y a b : ℝ}
    (split : p+q=1) (i : a*x=p) (j : b*y=q) :
    a*x+b*y=1 := by rw [i,j,split]

/-- If the integrated normal connection cost vanishes, a response of
minus twice the intrinsic curvature integral is necessary and sufficient. -/
theorem criterion {Λ A K R : ℝ} (identity : R=K-Λ*A) :
    R = -2*K ↔ Λ*A = 3*K := by constructor <;> intro h <;> linarith

/-- No calibration of the boost connection is needed for the exclusion.
K is the integral of Gaussian curvature and z the nonnegative connection cost. -/
theorem measured_zero {Λ A K R z g : ℝ}
    (hk : 0<K) (hz : 0≤z) (hg : g≠0)
    (identity : R=K-Λ*A-z) (reading : g*R=0) :
    Λ*A ≤ K ∧ Λ*A < 3*K := by
  have hr := (mul_eq_zero.mp reading).resolve_left hg
  constructor <;> linarith

assert_no_sorry density
assert_no_sorry two_terms
assert_no_sorry criterion
assert_no_sorry measured_zero
end Opposed
