import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Diagonal source work on a released probe. The calibration identities
below use no choice of chart radii, field shape or particular launch. -/

namespace OPH.ReciprocalSeam.Dipole

open Finset

/-- Bare field energy is shared by every probe word. The remaining
mixed work is linear in the incident field. -/
theorem mixed_work (rate f F : ℝ) :
    rate * (f+F)^2 - rate * F^2 - rate * f^2 = 2 * rate * f * F := by
  ring

/-- Term in the finite release curvature difference. With real
Hamiltonian matrix h, the inner coordinate commutator has entry
h(i,j)(x(j)-x(i)). The incident work changes only the outer commutator. -/
noncomputable def release {ι : Type*} [Fintype ι] (v x : ι → ℝ)
    (h : ι → ι → ℝ) (w : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, -v i * v j * (w i - w j) * (h i j * (x j - x i))

/-- Susceptibility measured before application of the field. -/
noncomputable def susceptibility {ι : Type*} [Fintype ι] (v x : ι → ℝ)
    (h : ι → ι → ℝ) (y : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, -v i * h i j * v j * (x j - x i) * (y j - y i)

variable {ι : Type*} [Fintype ι]

theorem release_from_calibration (v x : ι → ℝ) (h : ι → ι → ℝ) (w : ι → ℝ) :
    release v x h w = -susceptibility v x h w := by
  unfold release susceptibility
  rw [← sum_neg_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [← sum_neg_distrib]
  exact sum_congr rfl fun j _ => by ring

/-- Sustaining the same calibrated position and the same launch in
both arms makes the instantaneous response odd. A constant electric
self-energy shift is allowed independently in either arm. -/
theorem opposite_fields (v x : ι → ℝ) (h : ι → ι → ℝ) (w : ι → ℝ) (a b : ℝ) :
    release v x h (fun i => w i + a) + release v x h (fun i => -w i + b) = 0 := by
  unfold release
  rw [← sum_add_distrib]
  refine sum_eq_zero fun i _ => ?_
  rw [← sum_add_distrib]
  exact sum_eq_zero fun j _ => by ring

/-- No fixed population mixture of fixed launches can turn this odd
instantaneous response into a nonzero polarity-even signal. -/
theorem unread {α : Type*} [Fintype α] (population : α → ℝ)
    (v x : α → ι → ℝ) (h : ι → ι → ℝ) (w : ι → ℝ) (a b : ℝ) :
    (∑ k, population k * release (v k) (x k) h (fun i => w i + a)) +
    (∑ k, population k * release (v k) (x k) h (fun i => -w i + b)) = 0 := by
  rw [← sum_add_distrib]
  refine sum_eq_zero fun k _ => ?_
  rw [← mul_add, opposite_fields, mul_zero]

/-- Two separately calibrated uniform electric challenges. The row
coordinate is corrected by c times the first dipole coordinate and
d times the second. Any combination of the two uniform signals cancels. -/
theorem uniform_removal (c d a b u v w t : ℝ)
    (one : a = c*u + d*v) (two : b = c*w + d*t) (p q : ℝ) :
    p*a + q*b - c*(p*u + q*w) - d*(p*v + q*t) = 0 := by
  rw [one, two]
  ring

/-- In a principal direction with calibration e, the three colour
stocks carry the same weight and the weak lower carries the fourth.
The corrected position is a positive barycentre in that direction. -/
theorem positive_weights {e : ℝ} (lo : -1/12 < e) (hi : e < 1/4) :
    0 < 1/4-e ∧ 0 < 1/4+3*e ∧ 3*(1/4-e)+(1/4+3*e) = 1 := by
  exact ⟨by linarith, by linarith, by ring⟩

/-- Two distinct split eigenvalues exchange order when the gain
is reversed. The ordering uses the incident signal. -/
theorem split_reversal {lower upper : ℝ} (ordered : lower < upper) :
    -upper < -lower := neg_lt_neg ordered

assert_no_sorry mixed_work
assert_no_sorry release_from_calibration
assert_no_sorry opposite_fields
assert_no_sorry unread
assert_no_sorry uniform_removal
assert_no_sorry positive_weights
assert_no_sorry split_reversal

end OPH.ReciprocalSeam.Dipole
