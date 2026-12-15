import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local inversion of a stationary spherical radar and clock comparison.
The areal labels, common calibration, radial radar identity and physical
release law are supplied. The primitives may have arbitrary additive
constants. A finite list of equal readings does not give local constancy. -/

namespace ReciprocalSeam.ConeNewton

open scoped Topology
noncomputable section

def h (r : ℝ) := 1-r^2
def weight (r : ℝ) := 2*r / h r
def residual (n J P Q : ℝ → ℝ) (T r : ℝ) :=
  n r / h r + weight r * J r - P r - T * Q r

variable {r : ℝ}

theorem profile : HasDerivAt h (-2*r) r := by
  convert ((hasDerivAt_id' r).fun_pow 2).const_sub (1 : ℝ) using 1
  ring

theorem kernel (hh : 0 < h r) :
    HasDerivAt weight (2*(1+r^2)/(h r)^2) r := by
  have hw := ((hasDerivAt_id' r).const_mul (2 : ℝ)).fun_div profile hh.ne'
  convert hw using 1
  unfold h
  ring

variable {n J P Q : ℝ → ℝ} {dn dJ m D T : ℝ}

/-- The coefficient D is minus r² times the change of release acceleration.
P integrates the derivative of the weight times J, Q the target kernel. -/
theorem derivative (hr : 0 < r) (hh : 0 < h r)
    (hn : HasDerivAt n dn r) (hj : HasDerivAt J dJ r)
    (hp : HasDerivAt P (2*(1+r^2)/(h r)^2 * J r) r)
    (hq : HasDerivAt Q (1/(r^2*(h r)^2)) r)
    (radar : h r * dJ = 1/(r*h r) * m - n r)
    (release : D = r^2*(2*m/h r + h r * dn)) :
    HasDerivAt (residual n J P Q T) ((D-T)/(r^2*(h r)^2)) r := by
  have dj : dJ = (1/(r*h r)*m - n r)/h r :=
    (eq_div_iff hh.ne').mpr ((mul_comm _ _).trans radar)
  have hd := (((hn.fun_div profile hh.ne').add
    ((kernel hh).mul hj)).sub hp).sub (hq.const_mul T)
  convert hd using 1
  rw [release, dj]
  unfold weight
  field_simp
  ring

/-- Equality on an open neighbourhood suffices, even up to an unknown
constant offset. An isolated equality at r does not suffice. -/
theorem release_of_constant (hr : 0 < r) (hh : 0 < h r)
    (hn : HasDerivAt n dn r) (hj : HasDerivAt J dJ r)
    (hp : HasDerivAt P (2*(1+r^2)/(h r)^2 * J r) r)
    (hq : HasDerivAt Q (1/(r^2*(h r)^2)) r)
    (radar : h r * dJ = 1/(r*h r) * m - n r)
    (release : D = r^2*(2*m/h r + h r * dn))
    {c : ℝ} (survey : residual n J P Q T =ᶠ[𝓝 r] (fun _ => c)) :
    D = T := by
  have hd := derivative (T := T) hr hh hn hj hp hq radar release
  have hz := hd.unique ((hasDerivAt_const r c).congr_of_eventuallyEq survey)
  exact sub_eq_zero.mp ((div_eq_zero_iff.mp hz).resolve_right
    (mul_ne_zero (pow_ne_zero _ hr.ne') (pow_ne_zero _ hh.ne')))

/-- At fixed areal radius, the same two readings give the radial derivative
of the volume variation divided by 4π, assuming its spherical formula. -/
theorem volume_sign {v : ℝ} (hr : 0 < r) (hh : 0 < h r)
    (radar : h r * dJ = 1/(r*h r) * m - n r)
    (volume : v = r*m/(h r * Real.sqrt (h r))) :
    v = r^2 / Real.sqrt (h r) * (h r * dJ + n r) ∧ (0 < v ↔ 0 < m) := by
  have hs := Real.sqrt_pos.mpr hh
  rw [volume, radar, sub_add_cancel]
  constructor
  · field_simp
  · rw [lt_div_iff₀ (mul_pos hh hs), zero_mul, mul_pos_iff_of_pos_left hr]

assert_no_sorry profile
assert_no_sorry kernel
assert_no_sorry derivative
assert_no_sorry release_of_constant
assert_no_sorry volume_sign

end
end ReciprocalSeam.ConeNewton
