import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Two static spherical surveys. The units are c=1. Positive acceleration
points inward. Proper area, optical area on the same surfaces, optical
area at fixed optical volume and positive rest mass are distinct inputs.
This file checks finite algebra after the geometric identifications in NOTE.
-/

namespace ReciprocalSeam.ReturnArea.Lapse
noncomputable section
set_option autoImplicit false

/-- Use one common optical reference at both stations. Finite quantities,
    no weak-field expansion. -/
theorem clock_ratio (pa pb oa ob na nb ref : ℝ)
    (ha : 0 < pa) (hb : 0 < ob) (hn : 0 < na)
    (a : oa * na^2 = pa * ref^2)
    (b : ob * nb^2 = pb * ref^2) :
    (nb/na)^2 = (pb*oa)/(pa*ob) := by
  field_simp
  linear_combination pa*b - pb*a

/-- Linearized conversion, with delta = change of log(N/N_ref).
    P, T are area deficits on the identical proper-volume boundary. -/
theorem matched_surface (A da dop delta P T : ℝ)
    (survey : dop = da - 2*A*delta) (hp : P = -da) (ht : T = -dop) :
    T-P = 2*A*delta := by
  linarith

/-- Static angular comparison at two radii. nuB - nuA may be obtained
    without a second moving frame or the absolute lapse at the reference. -/
theorem angular_difference (x y A B c nuA nuB : ℝ)
    (hx : x = 2*A*(nuA-c)) (hy : y = 2*B*(nuB-c)) :
    A*y - B*x = 2*A*B*(nuB-nuA) := by
  rw [hx,hy]
  ring

/-- In the weak spherical vacuum control, nuB-nuA = mu(1/a-1/b).
    Here x,y are the two differences T-P. -/
theorem angular_mass (x y a b pi mu c : ℝ)
    (ha : 0 < a) (hb : 0 < b)
    (hx : x = 8*pi*a^2*(-mu/a-c)) (hy : y = 8*pi*b^2*(-mu/b-c)) :
    a^2*y-b^2*x = 8*pi*a*b*(b-a)*mu := by
  rw [hx,hy]
  field_simp
  ring

/-- Correct any common boundary displacement in the first variation
    about a round sphere. h is the displacement integral. -/
theorem move_boundary (r dA dV h : ℝ) :
    -r*(dA+2*h) + 2*(dV+r*h) = -r*dA + 2*dV := by
  ring

/-- Curvature identity in a static slice. For the optical perturbation
    h_ij - 2 nu delta_ij the double divergence changes by -2 Lap(nu),
    the Laplacian of the trace by -6 Lap(nu). -/
theorem optical_scalar (div tr lap : ℝ) :
    ((div-2*lap)-(tr-6*lap))/2 = (div-tr)/2 + 2*lap := by
  ring

/-- Finite cancellation of arbitrary interior moments. F is the
    enclosed lapse flux, J its second moment, and x,y stand for O-P
    (each area compared at its own fixed volume). -/
theorem flux (a b x y F J : ℝ)
    (ha : a*x = a^2*F-J) (hb : b*y = b^2*F-J) :
    b*y-a*x = (b^2-a^2)*F := by
  linear_combination hb-ha

/-- Same cancellation for a shell reading: the inner contribution
    to the integrated flux can be arbitrary and is common to both. -/
theorem shell (a b x y inner observed : ℝ)
    (ha : a*x = 2*inner) (hb : b*y = 2*(inner + observed)) :
    b*y-a*x = 2*observed := by
  linarith

/-- Positive inward weak radial release from a constant flux
    and one independent comparison of the two optical surveys. -/
theorem release (a b x y F J pi r accel : ℝ)
    (ha : a*x = a^2*F-J) (hb : b*y = b^2*F-J)
    (hg : 4*pi*r^2*accel = F) :
    4*pi*(b^2-a^2)*r^2*accel = b*y-a*x := by
  linear_combination (b^2-a^2)*hg - hb + ha

/-- If rest mass and lapse flux agree in the conventional Einstein
    normalization, the optical-volume estimator is twice the proper one.
    J and I may be different interior moments. -/
theorem doubled (a b pa pb oa ob F I J : ℝ)
    (ha : a*pa = a^2*F-I) (hb : b*pb = b^2*F-I)
    (ka : a*(oa-pa) = a^2*F-J) (kb : b*(ob-pb) = b^2*F-J) :
    b*ob-a*oa = 2*(b*pb-a*pa) := by
  linear_combination kb-ka-hb+ha

/-- Nonnegative compact density increment, F=4*pi*G*delta M,
    I=4*pi*G*integral r² delta rho. invB is the reciprocal reference
    radius, including zero for a static reference at infinity. -/
theorem far_reference (R invB F I P T : ℝ)
    (hr : 0 < R) (hf : 0 ≤ F) (hi : 0 ≤ I)
    (hfar : 2*R*invB ≤ 1)
    (hp : R*P = R^2*F-I)
    (ht : T-P = 2*R*F*(R*invB-1)) : T ≤ 0 := by
  have upper : R*T ≤ 0 := by
    calc
      _ = R^2*F*(2*R*invB-1)-I := by linear_combination hp + R*ht
      _ ≤ 0 := sub_nonpos.mpr (le_trans
        (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (sq_nonneg R) hf)
          (sub_nonpos.mpr hfar)) hi)
  exact nonpos_of_mul_nonpos_right upper hr

/-- Numerator error for both estimators, with their respective weights. -/
theorem error (u v x y xhat yhat ex ey : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hx : |xhat-x| ≤ ex) (hy : |yhat-y| ≤ ey) :
    |(u*yhat-v*xhat)-(u*y-v*x)| ≤ u*ey+v*ex := by
  rw [show (u*yhat-v*xhat)-(u*y-v*x) = u*(yhat-y)-v*(xhat-x) by ring]
  apply le_trans (abs_sub _ _)
  rw [abs_mul,abs_mul,abs_of_nonneg hu,abs_of_nonneg hv]
  exact add_le_add (mul_le_mul_of_nonneg_left hy hu) (mul_le_mul_of_nonneg_left hx hv)

assert_no_sorry clock_ratio
assert_no_sorry matched_surface
assert_no_sorry angular_difference
assert_no_sorry angular_mass
assert_no_sorry move_boundary
assert_no_sorry optical_scalar
assert_no_sorry flux
assert_no_sorry shell
assert_no_sorry release
assert_no_sorry doubled
assert_no_sorry far_reference
assert_no_sorry error
end
end ReciprocalSeam.ReturnArea.Lapse
