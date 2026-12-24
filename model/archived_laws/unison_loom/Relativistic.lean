import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One real mode of the proposed Klein–Gordon extension of QUANTUM_SURFACE.md.
The scalar's coordinates q,p have commutator 6iκ in the chosen units.
They are sampled every h and compared through X,P. The proofs concern
the mode transfer, canonical measurements, kicks and symmetrized vacuum
covariance. They assume the optical chart, external forces and detector
calibrations. No measured wave speed, quantum action, locality of the
detector or validity outside the compared bands follows from this file.
-/

namespace Loom.Relativistic
noncomputable section
open Real

-- A local scalar on the unit sphere has ω² = mass² + speed² ℓ(ℓ+1).
def massSq (u v : ℝ) : ℝ := (3*u^2 - v^2)/2
def speedSq (u v : ℝ) : ℝ := (v^2 - u^2)/4

theorem two_bands (u v : ℝ) :
    massSq u v + 2*speedSq u v = u^2 ∧
    massSq u v + 6*speedSq u v = v^2 ∧
    massSq u v + 12*speedSq u v = (5*v^2 - 3*u^2)/2 := by
  unfold massSq speedSq
  constructor
  · ring
  constructor <;> ring

theorem stable {u v : ℝ} (lower : u^2 < v^2) (upper : v^2 < 3*u^2) :
    0 < speedSq u v ∧ 0 < massSq u v := by
  unfold massSq speedSq
  constructor <;> linarith

-- Applied separately to each coefficient multiplying q and p, a linear
-- polynomial in the positive spherical Laplacian fits the two bands.
def multiplier (u v z : ℝ) : ℝ := ((6-z)*u + (z-2)*v)/4

theorem interpolate (u v : ℝ) :
    multiplier u v 2 = u ∧ multiplier u v 6 = v := by
  unfold multiplier
  constructor <;> ring

def X (A q : ℝ) : ℝ := A*q
def P (A h k q p : ℝ) : ℝ := p/A + h*k^2/2 * X A q

theorem canonical {A : ℝ} (ha : A ≠ 0) (h k q p r s : ℝ) :
    X A q * P A h k r s - X A r * P A h k q p = q*s - r*p := by
  unfold P X
  field_simp
  ring

-- A momentum impulse F includes the classical drive J − h k m and
-- the magnetic pointer kick. A P measurement can kick X by b alone.
theorem kicks {A : ℝ} (ha : A ≠ 0) (h k q p F b : ℝ) :
    P A h k q (p + A*F) = P A h k q p + F ∧
    X A (q+b/A) = X A q + b ∧
    P A h k (q+b/A) (p-A*(h*k^2/2)*b) = P A h k q p := by
  unfold P X
  refine ⟨?_, ?_, ?_⟩ <;> field_simp <;> ring

-- For h,k > 0 and 0 < hk < 2 choose the principal positive frequency.
-- ρ = sin(hω)/h is the frequency entering the invariant covariance.
def frequency (h k : ℝ) : ℝ := 2*arcsin (h*k/2)/h
def rho (h k : ℝ) : ℝ := k*√(1-(h*k/2)^2)

theorem calibration {h k : ℝ} (hh : 0 < h) (hk : 0 < k) (cut : h*k < 2) :
    0 < frequency h k ∧ 0 < rho h k ∧
    sin (h * frequency h k) = h * rho h k ∧
    cos (h * frequency h k) = 1 - h^2*k^2/2 ∧
    (rho h k)^2 + (h*k^2/2)^2 = k^2 := by
  have hpos : 0 < h*k/2 := by linarith [mul_pos hh hk]
  have hl : -1 ≤ h*k/2 := by linarith
  have hr : h*k/2 ≤ 1 := by linarith
  have hdisc : 0 < 1-(h*k/2)^2 := by
    nlinarith [mul_pos (show 0 < 1-h*k/2 by linarith) (show 0 < 1+h*k/2 by linarith)]
  have heq : h * frequency h k = 2 * arcsin (h*k/2) := by
    unfold frequency
    field_simp
  rw [heq]
  refine ⟨div_pos (mul_pos (by norm_num) (arcsin_pos.mpr hpos)) hh,
    mul_pos hk (Real.sqrt_pos.mpr hdisc), ?_, ?_, ?_⟩
  · rw [sin_two_mul, sin_arcsin hl hr, cos_arcsin]
    unfold rho
    ring
  · rw [cos_two_mul_eq_one_sub, sin_arcsin hl hr]
    ring
  · unfold rho
    rw [mul_pow, Real.sq_sqrt hdisc.le]
    ring

theorem scale {ω r : ℝ} (hw : 0 < ω) (hr : 0 < r) :
    0 < √(ω/r) ∧ ω = (√(ω/r))^2 * r := by
  refine ⟨Real.sqrt_pos.mpr (div_pos hw hr), ?_⟩
  rw [Real.sq_sqrt (div_pos hw hr).le, div_mul_cancel₀ _ hr.ne']

-- Exact sampled KG flow, after the drive impulse and before the closing
-- probe recoil. The reported magnetic mean is k X + m.
theorem sample {h k ω S C A r : ℝ}
    (ha : A ≠ 0) (hr : r ≠ 0)
    (hw : ω = A^2*r) (hs : S = h*r) (hc : C = 1-h^2*k^2/2)
    (hv : r^2 + (h*k^2/2)^2 = k^2) (q p J m : ℝ) :
    let kick := p + A*(J-h*k*m)
    let q' := C*q + (S/ω)*kick
    let p' := C*kick - ω*S*q
    let out := P A h k q p + J - h*k*(k*X A q + m)
    P A h k q' p' = out ∧ X A q' = X A q + h*out := by
  dsimp only
  rw [hw, hs, hc]
  unfold P X
  constructor
  · field_simp
    linarith only [congrArg (fun z => (h*A^2*q)*z) hv]
  · field_simp
    ring

-- The constructor supplies the measured comparison variables using
-- actual sine and cosine of the principal positive-frequency branch.
theorem bridge {h k : ℝ} (hh : 0 < h) (hk : 0 < k) (cut : h*k < 2) :
    let ω := frequency h k
    let A := √(ω / rho h k)
    ∀ q p J m : ℝ,
      let kick := p + A*(J-h*k*m)
      let q' := cos (h*ω)*q + (sin (h*ω)/ω)*kick
      let p' := cos (h*ω)*kick - ω*sin (h*ω)*q
      let out := P A h k q p + J - h*k*(k*X A q + m)
      P A h k q' p' = out ∧ X A q' = X A q + h*out := by
  obtain ⟨hw, hr, hs, hc, hv⟩ := calibration hh hk cut
  obtain ⟨ha, he⟩ := scale hw hr
  exact sample ha.ne' hr.ne' he hs hc hv

-- For symmetrized vacuum covariance diag(3κ/ω,3κω) the following
-- three entries are Var X, Cov(X,P), Var P, in that order.
theorem covariance {h k ω A r : ℝ} (ha : A ≠ 0) (hr : r ≠ 0)
    (hw : ω = A^2*r) (hv : r^2 + (h*k^2/2)^2 = k^2) (κ : ℝ) :
    A^2*(3*κ/ω) = 3*κ/r ∧
    A*(h*k^2/2*A)*(3*κ/ω) = 3*κ/r * (h*k^2/2) ∧
    (h*k^2/2*A)^2*(3*κ/ω) + 3*κ*ω/A^2 = 3*κ/r * k^2 := by
  rw [hw]
  refine ⟨?_, ?_, ?_⟩
  · field_simp
  · field_simp
  · field_simp
    linarith only [congrArg (fun z => κ*z) hv]

theorem determinant {h k r : ℝ} (hr : r ≠ 0)
    (hv : r^2 + (h*k^2/2)^2 = k^2) (κ : ℝ) :
    (3*κ/r)*(3*κ/r * k^2) - (3*κ/r * (h*k^2/2))^2 = 9*κ^2 := by
  field_simp
  linarith only [congrArg (fun z => κ^2*z) hv]

assert_no_sorry two_bands
assert_no_sorry stable
assert_no_sorry interpolate
assert_no_sorry canonical
assert_no_sorry kicks
assert_no_sorry calibration
assert_no_sorry scale
assert_no_sorry sample
assert_no_sorry bridge
assert_no_sorry covariance
assert_no_sorry determinant

end
end Loom.Relativistic
