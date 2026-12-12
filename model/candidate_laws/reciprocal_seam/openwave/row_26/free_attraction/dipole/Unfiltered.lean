import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Finite-dwell response to a weak stationary electric source.
The coefficients encode a fixed quadratic response of a vector meter.
The same launch and the same lab axes are used on both sides. -/

namespace OPH.ReciprocalSeam.Dipole

open Finset

variable {I J : Type*} [Fintype I] [Fintype J]

/-- A fixed bilinear coefficient of a finite vector meter read on axis u. -/
noncomputable def response (B : I → J → J → ℝ) (u : I → ℝ)
    (w v : J → ℝ) : ℝ := ∑ i, ∑ j, ∑ k, u i * B i j k * w j * v k

/-- Only the leading uniform voltage and the bearing reverse between opposite
sides of the source. Its quadratic voltage keeps the same sign. -/
theorem opposite_bearings (B : I → J → J → ℝ) (u : I → ℝ) (w v : J → ℝ) :
    response B (-u) (-w) (-w) = -response B u w w ∧
    response B (-u) (-w) v = response B u w v ∧
    response B (-u) v (-w) = response B u v w := by
  unfold response
  simp [Finset.sum_neg_distrib]

/-- The radial even coefficient cannot be strictly inward on both opposite
bearings. No symmetry of the material or of the guide is required. -/
theorem no_common_positive (B : I → J → J → ℝ) (u : I → ℝ) (w : J → ℝ)
    (p : 0 ≤ response B u w w) (q : 0 ≤ response B (-u) (-w) (-w)) :
    response B u w w = 0 := by
  rw [(opposite_bearings B u w w).1] at q
  exact le_antisymm (neg_nonneg.mp q) p

/-- A finite-radius bound in the presence of remainders after multiplication
by R². a is the common inverse-cube term divided by R. -/
theorem residual (y z b a e : ℝ) (yErr : |y - (b+a)| ≤ e)
    (zErr : |z - (-b+a)| ≤ e) : |(y+z)/2-a| ≤ e := by
  rw [abs_le] at *
  constructor <;> linarith

/-- Expanding the two polarities of a scalar channel cancels odd powers.
The displayed third order arises from the two different orders of voltage. -/
theorem mixed_order (u v s a b c : ℝ) :
    let w := u*s+v*s^2
    ((a*w + b*w^2 + c*w^3) + (a*(-w) + b*(-w)^2 + c*(-w)^3))/2 =
      b*u^2*s^2 + 2*b*u*v*s^3 + b*v^2*s^4 := by
  dsimp
  ring

assert_no_sorry opposite_bearings
assert_no_sorry no_common_positive
assert_no_sorry residual
assert_no_sorry mixed_order

end OPH.ReciprocalSeam.Dipole
