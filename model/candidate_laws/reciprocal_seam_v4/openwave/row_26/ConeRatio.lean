import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A compressed comparison on a connected open band. The shell calibration
m = T, radial radar equations and geodesic interpretation of the release
are supplied. Equality of the compressed profiles is required throughout
the band, independently of the single radar anchor. -/

namespace ReciprocalSeam.ConeRatio

noncomputable section

def h (r : ℝ) := 1-r^2

def target (B T r : ℝ) := B - T/(r*h r)

variable {r : ℝ}

/-- The two measured fractional shifts enter only through this sum. -/
theorem compression (hr : 0 < r) (n J : ℝ) :
    (2*h r*J/r)/2 + (n+r*J) = n+J/r := by
  unfold h
  field_simp
  ring

theorem profile : HasDerivAt h (-2*r) r := by
  convert ((hasDerivAt_id' r).fun_pow 2).const_sub (1 : ℝ) using 1
  ring

/-- The weighted radar difference loses its derivative under the
homogeneous comparison equation. -/
theorem integrating_factor {K : ℝ → ℝ} {dK : ℝ}
    (hr : 0 < r) (hh : 0 < h r) (hk : HasDerivAt K dK r)
    (eq : h r * dK = K r / r) :
    HasDerivAt (fun x => Real.sqrt (h x) / x * K x) 0 r := by
  have hs := Real.sqrt_pos.mpr hh
  have sq := Real.sq_sqrt hh.le
  have factor : HasDerivAt (fun x => Real.sqrt (h x) / x)
      (-1/(r^2*Real.sqrt (h r))) r := by
    convert (profile.sqrt hh.ne').fun_div (hasDerivAt_id' r) hr.ne' using 1
    field_simp
    unfold h at sq ⊢
    nlinarith only [sq]
  have dk : dK = K r / r / h r :=
    (eq_div_iff hh.ne').mpr ((mul_comm _ _).trans eq)
  convert factor.mul hk using 1
  rw [dk]
  field_simp
  linear_combination -K r * sq

/-- One agreement at Middle fixes the remaining integration constant.
The connected band may be any open subinterval of the static patch. -/
theorem unique {s : Set ℝ} {J Q n N j q : ℝ → ℝ} {T w : ℝ}
    (ho : IsOpen s) (hc : IsPreconnected s)
    (domain : ∀ x ∈ s, 0 < x ∧ 0 < h x)
    (measured : ∀ x ∈ s, HasDerivAt J (j x) x ∧ h x * j x = T/(x*h x) - n x)
    (expected : ∀ x ∈ s, HasDerivAt Q (q x) x ∧ h x * q x = T/(x*h x) - N x)
    (comparison : ∀ x ∈ s, n x + J x/x = N x + Q x/x)
    (hw : w ∈ s) (anchor : J w = Q w) :
    s.EqOn J Q ∧ s.EqOn n N := by
  let f := fun x => Real.sqrt (h x)/x * (J x - Q x)
  have zero : ∀ x ∈ s, HasDerivAt f 0 x := by
    intro x hx
    obtain ⟨hx₁, hx₂⟩ := domain x hx
    obtain ⟨hj, ej⟩ := measured x hx
    obtain ⟨hq, eq⟩ := expected x hx
    apply integrating_factor hx₁ hx₂ (hj.sub hq)
    change h x * (j x - q x) = (J x - Q x) / x
    rw [mul_sub, ej, eq, sub_div]
    linear_combination -(comparison x hx)
  have same : s.EqOn J Q := by
    intro x hx
    have cal : f x = f w := ho.is_const_of_deriv_eq_zero hc
      (fun y hy => (zero y hy).differentiableAt.differentiableWithinAt)
      (fun {_} hy => (zero _ hy).deriv) hx hw
    dsimp [f] at cal
    rw [anchor, sub_self, mul_zero] at cal
    have pos := div_pos (Real.sqrt_pos.mpr (domain x hx).2) (domain x hx).1
    exact sub_eq_zero.mp ((mul_eq_zero.mp cal).resolve_left pos.ne')
  refine ⟨same, ?_⟩
  intro x hx
  have a := comparison x hx
  rw [same hx] at a
  exact add_right_cancel a

/-- Agreement with the target lapse up to an arbitrary constant B
gives the release coefficient T throughout the open band. -/
theorem release {s : Set ℝ} {n : ℝ → ℝ} {T B : ℝ}
    (ho : IsOpen s) (hr : 0 < r) (hh : 0 < h r)
    (same : s.EqOn n (target B T)) (inside : r ∈ s) :
    r^2*(2*T/h r + h r * deriv n r) = T := by
  have hd := ((((hasDerivAt_id' r).mul profile).inv (mul_pos hr hh).ne').const_mul T).const_sub B
  have law : n =ᶠ[nhds r] (fun x => B - T * (x*h x)⁻¹) := by
    filter_upwards [ho.mem_nhds inside] with x hx
    rw [same hx, target, div_eq_mul_inv]
  rw [(hd.congr_of_eventuallyEq law).deriv]
  simp only [Pi.mul_apply]
  field_simp
  unfold h
  ring

assert_no_sorry compression
assert_no_sorry profile
assert_no_sorry integrating_factor
assert_no_sorry unique
assert_no_sorry release

end
end ReciprocalSeam.ConeRatio
