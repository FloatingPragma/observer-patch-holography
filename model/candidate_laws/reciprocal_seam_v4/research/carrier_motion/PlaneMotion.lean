import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PlaneMotion

/-- Real and imaginary components of the two surface smears. -/
theorem split (a b c d q : ℝ) (hq : 0 < q) :
    ((a+q*d)^2+(b-q*c)^2+(a-q*d)^2+(b+q*c)^2)/(2*q) =
    (a^2+b^2)/q + q*(c^2+d^2) := by
  field_simp
  ring

/-- The even and signed differences recover both inputs at every q > 0. -/
theorem recover {K : Type} [Field K] (a b q : K) (h : 2*q ≠ 0) :
    ((a-q*b)+(a+q*b))/2 = a ∧ ((a+q*b)-(a-q*b))/(2*q) = b := by
  have ht : (2:K) ≠ 0 := left_ne_zero_of_mul h
  constructor
  · exact (div_eq_iff ht).mpr (by ring)
  · exact (div_eq_iff h).mpr (by ring)

/-- Four inverse readings with a left inverse give the coefficient vector. -/
theorem unique {K : Type} [Field K]
    (A B : Matrix (Fin 4) (Fin 4) K)
    (h : B*A = 1) {x y : Fin 4 → K} (e : A.mulVec x = A.mulVec y) : x = y := by
  have eq := congrArg B.mulVec e
  rwa [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, h,
    Matrix.one_mulVec, Matrix.one_mulVec] at eq

/-- Depth and normal bias, with complex gain and the two planar readings.
The formula works over a field where 2 is invertible. -/
theorem signedDepth {K : Type} [Field K] (s c z : K)
    (h : 2*c ≠ 0) (hs : s ≠ 0) :
    (2*z/(c*s^2))*(c*s)^2/(2*c) = z := by
  have hc := right_ne_zero_of_mul h
  have ht := left_ne_zero_of_mul h
  field_simp

/-- Angular variance and the mean of the squared derivative of the
real envelope, after integration of the momentum direction. -/
theorem spread (a b m t : ℝ) (mean : a*m=b) :
    a^2+b^2-2*a*b*m + t^2*(1+m^2-2*m*m) =
    a^2-b^2 + t^2*(1-m^2) := by
  rw [← mean]
  ring

/-- A detector with a bounded second moment and a centre uncertainty e.
D is squared displacement to the exact centre. The 0/1 tag records
whether the reading is outside the reported ball. -/
theorem concentration {ι : Type} [Fintype ι] (p D tag : ι → ℝ)
    (R e V : ℝ) (he : e < R) (hp : ∀ i, 0 ≤ p i)
    (event : ∀ i, tag i*(R-e)^2 ≤ D i)
    (moment : ∑ i, p i*D i ≤ V) :
    ∑ i, p i*tag i ≤ V/(R-e)^2 := by
  apply (le_div_iff₀ (pow_pos (sub_pos.mpr he) 2)).mpr
  rw [Finset.sum_mul]
  refine le_trans (Finset.sum_le_sum ?_) moment
  intro i _
  rw [mul_assoc]
  exact mul_le_mul_of_nonneg_left (event i) (hp i)

/-- The chosen confidence margin for the 125 locations. -/
theorem grid (V e : ℝ) (hv : V ≤ 0.009279) (he : e ≤ 0.000001) :
    V/(0.99-e)^2 < 0.0095 := by
  apply (div_lt_iff₀ (pow_pos (show 0 < 0.99-e by linarith) 2)).mpr
  nlinarith [sq_nonneg (0.000001-e)]

/-- After the vector residual has been bounded, charge the error of
each signed component at its actual filter gain. -/
theorem window {ι : Type} [Fintype ι] (y z : ι → ℝ) (r e a : ℝ)
    (res : |a| ≤ r) (noise : ∀ i, |y i| ≤ e*z i) :
    |a + ∑ i, y i| ≤ r + e * ∑ i, z i := by
  apply le_trans (abs_add_le ..)
  apply add_le_add res
  rw [Finset.mul_sum]
  exact le_trans (Finset.abs_sum_le_sum_abs ..)
    (Finset.sum_le_sum (fun i _ => noise i))

/-- Two answers with separation exceeding twice the error radius
cannot have the same complex prediction (apply along the chord). -/
theorem distinct (x y u v r : ℝ)
    (h : 2*r < y-x) (hx : |x-u| ≤ r) (hy : |y-v| ≤ r) :
    u < v := by
  linarith [(abs_le.mp hx).1, (abs_le.mp hy).2]

assert_no_sorry window
assert_no_sorry distinct
assert_no_sorry split
assert_no_sorry recover
assert_no_sorry unique
assert_no_sorry signedDepth
assert_no_sorry spread
assert_no_sorry concentration
assert_no_sorry grid

end ReciprocalSeamV4.PlaneMotion
