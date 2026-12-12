import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
A closed electric probe, a three-seam readout, and a bound on the two-dimensional
area inferred from the quadratic response. The clock and barycentric area
conventions must be supplied. There is no three-dimensional premise here.
-/

namespace OPH.OpticalArea

set_option autoImplicit false

/-- A one-step change of a signed seam is the difference of its two face
increments. The endpoint three faces away lies beyond a first-ring launch
and one update. The two intermediate increments can be arbitrary. -/
theorem recover {u v w d a b c : ℝ}
    (h₁ : a = u - v) (h₂ : b = v - w) (h₃ : c = w - d)
    (dark : d = 0) : a + b + c = u := by linarith

variable {ι : Type*} [Fintype ι]

/-- A directional square response is determined by three measurements. -/
theorem predict (x y : ι → ℝ) (gain a b : ℝ) :
    gain * (∑ i, (a*x i + b*y i)^2) =
      a^2 * (gain * ∑ i, x i^2) + b^2 * (gain * ∑ i, y i^2) +
      a*b * ((gain * ∑ i, (x i + y i)^2) - (gain * ∑ i, x i^2) -
        (gain * ∑ i, y i^2)) := by
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- Fan area is bounded by the determinant of the measured second moment.
A permutation orders the half-edges around the face. Entries may be
repeated or parallel. Orthogonalizing x against y preserves the wedge. -/
theorem fan_bound (p : Equiv.Perm ι) (x y : ι → ℝ)
    (hy : 0 < ∑ i, y i ^ 2) :
    (∑ i, (x i*y (p i) - y i*x (p i))) ^ 2 ≤
      4 * ((∑ i, x i^2)*(∑ i, y i^2) - (∑ i, x i*y i)^2) := by
  let Y := ∑ i, y i ^ 2
  let B := ∑ i, x i * y i
  let D := (∑ i, x i^2)*Y - B^2
  let z (i : ι) := Y*x i - B*y i
  have hz : (∑ i, z i^2) = Y * D := by
    calc
      (∑ i, z i^2) = ∑ i, (Y^2*x i^2 - (2*Y*B)*(x i*y i) + B^2*y i^2) := by
        apply Finset.sum_congr rfl
        intro i _
        unfold z
        ring
      _ = Y * D := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
            ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum]
        change Y^2 * (∑ i, x i^2) - (2*Y*B)*B + B^2 * Y = Y * D
        unfold D
        ring
  have h₁ := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ z (fun i => y (p i))
  have h₂ := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ y (fun i => z (p i))
  rw [hz, show (∑ i, y (p i)^2) = Y from Equiv.sum_comp p (fun i => y i^2)] at h₁
  rw [show (∑ i, z (p i)^2) = Y*D from
        (Equiv.sum_comp p (fun i => z i^2)).trans hz] at h₂
  let P := ∑ i, z i * y (p i)
  let Q := ∑ i, y i * z (p i)
  have hw : Y * (∑ i, (x i*y (p i) - y i*x (p i))) = P-Q := by
    unfold P Q
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    unfold z
    ring
  change P^2 ≤ Y * D * Y at h₁
  change Q^2 ≤ Y * (Y * D) at h₂
  change _ ≤ 4 * D
  have hp : 0 < Y^2 := pow_pos hy 2
  apply le_of_mul_le_mul_left _ hp
  rw [← mul_pow, hw]
  nlinarith only [h₁, h₂, sq_nonneg (P+Q)]

/-- With c2 step 1/3 and one comparison per tick, a cell of wave weight m
has inverse metric M/(18m), where M is the offset second moment. A third of
each incident triangle gives chart area wedge/6. Removing the square root
from the measured area gives the equality below. -/
theorem calibrated_bound (p : Equiv.Perm ι) (x y : ι → ℝ)
    (hy : 0 < ∑ i, y i ^ 2) (m area : ℝ) (hm : 0 < m)
    (hd : 0 < (∑ i, x i^2)*(∑ i, y i^2) - (∑ i, x i*y i)^2)
    (measurement : area^2 * ((∑ i, x i^2)*(∑ i, y i^2) - (∑ i, x i*y i)^2)
        = 9*m^2 * (∑ i, (x i*y (p i) - y i*x (p i)))^2) :
    area ≤ 6*m := by
  have h := mul_le_mul_of_nonneg_left (fan_bound p x y hy)
    (show 0 ≤ 9*m^2 by nlinarith [sq_nonneg m])
  rw [← measurement] at h
  have hs : area^2 ≤ (6*m)^2 := by
    apply le_of_mul_le_mul_right _ hd
    linarith only [h]
  nlinarith

/-- Recover one component of each interior coordinate from the outside
first moments. Each single has four external contacts, each double has
eight, and the two cells have two mutual connections. -/
theorem outside_centres (ρ a b u v : ℝ) (hρ : 0 < ρ)
    (hs : a = ρ*(6*u - 2*v)) (hd : b = ρ*(5*v-u)) :
    (5*a + 2*b)/(28*ρ) = u ∧ (a + 6*b)/(28*ρ) = v := by
  rw [hs, hd]
  constructor <;> field_simp <;> ring

/-- For one test direction x, write z for the focal coordinate, t for
the other cell, and m for the common optical weight. h is the number
of mutual edges divided by m. The moment on the exterior uses x².
The local check uses (x-z)² on every neighbour including the other
cell. The zero-drift condition cancels the linear term. -/
theorem outside_to_local (x : ι → ℝ) (z t m h : ℝ)
    (degree : (∑ _i : ι, (1:ℝ)) = 4*m)
    (drift : (∑ i, x i) = m*((4+h)*z-h*t)) :
    (∑ i, (x i-z)^2) + h*m*(t-z)^2 =
      (∑ i, x i^2) + m*(h*t^2-(4+h)*z^2) := by
  have hx : (∑ i, (x i-z)^2) =
      (∑ i, x i^2) - 2*z*(∑ i, x i) + z^2*(∑ _i : ι, (1:ℝ)) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib,
        ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hx, degree, drift]
  ring

/-- Balanced donors at 59. In a fixed unit equilateral frame the axis
along the closed side has signed excess -1/36 (single) or +5/72 (double)
over 1/6. The donor axes have squared projections 1/4 and 3/4. -/
theorem angular_response (p x y : ℝ) :
    p * ((x^2+y^2)/6 - x^2/36) +
    (1-p) * ((x^2+y^2)/6 + (5/72)*(x^2/4 + 3*y^2/4)) =
      ((53-13*p)*x^2 + (63-15*p)*y^2)/288 := by ring

/-- The fractional slopes of these two eigenvalues have ratio strictly
between one and two. This distinguishes the stated identification with
areal-radius vacuum coefficients, which would give two or its reciprocal. -/
theorem slope_ratio (p : ℝ) (hp' : p ≤ 1) :
    1 < (13/(53-13*p))/(15/(63-15*p)) ∧
    (13/(53-13*p))/(15/(63-15*p)) < 2 := by
  have ha : 0 < 53 - 13*p := by linarith
  have hb : 0 < 63 - 15*p := by linarith
  constructor <;> field_simp <;> linarith

/-- A transfer between the two equally populated masks has zero entropy
slope. Unequal measured areas therefore refute a *positive* constant
calibration on all mask tangents at common fixed volume. -/
theorem mask_test (η left right : ℝ) (h : 0 < η)
    (stationary : 0 + η * (left-right) = 0) : left = right := by
  rw [zero_add] at stationary
  exact sub_eq_zero.mp ((mul_eq_zero.mp stationary).resolve_left (ne_of_gt h))

assert_no_sorry recover
assert_no_sorry predict
assert_no_sorry fan_bound
assert_no_sorry calibrated_bound
assert_no_sorry outside_centres
assert_no_sorry outside_to_local
assert_no_sorry angular_response
assert_no_sorry slope_ratio
assert_no_sorry mask_test

end OPH.OpticalArea
