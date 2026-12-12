import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-!
Finite angular identities and the local point-particle test.
The field kernel, interpretation of momentum and dispersion relations
enter separately. The rms direction spread of a packet is an extra input.
-/

namespace OPH.ReciprocalSeam.OpticalRecoil

noncomputable def moment (x y k : ℝ) (n : ℕ) :=
  2 * (x^n + ((x+k*y)/2)^n + ((-x+k*y)/2)^n)

/-- Opposite directions have identical even powers. k stands for √3. -/
theorem moments (x y k : ℝ) (hu : x^2+y^2=1) (hk : k^2=3) :
    moment x y k 2 = 3 ∧ moment x y k 4 = 9/4 := by
  unfold moment
  constructor
  · calc
      _ = 3*x^2 + k^2*y^2 := by ring
      _ = _ := by rw [hk]; linarith
  · calc
      _ = 9/4*x^4 + (3/2)*x^2*k^2*y^2 + (k^2)^2*y^4/4 := by ring
      _ = 9/4*(x^2+y^2)^2 := by rw [hk]; ring
      _ = _ := by rw [hu]; ring

noncomputable def split (r t dr dt : ℝ) := dr/r - dt/t

/-- The radial weight is x²(1−x²)/3 and the transverse weight is x⁴/3
    because a physical step is perpendicular to its dual write. -/
theorem directional (x y k J : ℝ) (hu : x^2+y^2=1) (hk : k^2=3) :
    let r := -2*J*(moment x y k 2 - moment x y k 4)/3
    let t := -2*J*moment x y k 4/3
    r = -J/2 ∧ t = -3*J/2 ∧ r-t=J := by
  obtain ⟨h2,h4⟩ := moments x y k hu hk
  dsimp
  rw [h2,h4]
  constructor
  · ring
  · constructor <;> ring

theorem acceleration (F X c R : ℝ) :
    F * (X/(8*c*R)) / (16*R) = F*X/(128*c*R^2) := by
  ring

/-- The scalar factor and its derivative can both be unknown. -/
theorem proportional (r t dr dt s ds : ℝ) (hr : 0 < r) (ht : 0 < t) (hs : 0 < s) :
    split (s*r) (s*t) (ds*r+s*dr) (ds*t+s*dt) = split r t dr dt := by
  unfold split
  field_simp
  ring

/-- Multiply both Hessian entries by E³. For a packet with weight w on
    the radial pair and 1-w on the transverse pair, a change of w alone
    gives derivatives -P², P². The split at w=1/2 is already nonzero. -/
theorem spread (m P : ℝ) (hm : 0 < m) (hp : 0 < P) :
    split (m^2 + P^2/2) (m^2 + P^2/2) (-(P^2)) (P^2) < 0 := by
  unfold split
  have h : 0 < P^2/(m^2 + P^2/2) := by positivity
  rw [neg_div]
  linarith

assert_no_sorry moments
assert_no_sorry directional
assert_no_sorry acceleration
assert_no_sorry proportional
assert_no_sorry spread
end OPH.ReciprocalSeam.OpticalRecoil
