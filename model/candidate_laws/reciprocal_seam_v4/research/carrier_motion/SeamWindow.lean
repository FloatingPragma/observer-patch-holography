import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamWindow

/-- Double summation by parts. Use zero weights at both ends, so
the wrap of a finite interval makes no contribution. -/
theorem transfer {ι : Type} [Fintype ι] (τ : Equiv.Perm ι)
    (v q : ι → ℝ) :
    ∑ i, v i*(2*q i-q (τ i)-q (τ.symm i)) =
    ∑ i, (2*v i-v (τ.symm i)-v (τ i))*q i := by
  have a : ∑ i, v i*q (τ i) = ∑ i, v (τ.symm i)*q i := by
    simpa using Equiv.sum_comp τ (fun i => v (τ.symm i)*q i)
  have b : ∑ i, v i*q (τ.symm i) = ∑ i, v (τ i)*q i := by
    simpa using Equiv.sum_comp τ.symm (fun i => v (τ i)*q i)
  simp only [mul_sub, sub_mul, Finset.sum_sub_distrib]
  rw [a,b]
  simp only [mul_assoc,mul_left_comm]

/-- The two strengths invert the two complex channels.
Scalings are absorbed into a and b. -/
theorem decode {K : Type} [Field K] (a b : K) :
    let y := -a+b
    let z := -2*a+4*b
    z-4*y=2*a ∧ z-2*y=2*b := by
  dsimp
  constructor <;> ring

/-- The same local mode occurs twice and four times, even with
nonzero complex phase in the unknown mode overlap. -/
theorem phase {K : Type} [Field K] (a w z : K)
    (ha : a ≠ 0) (hz : z ≠ 0) :
    (a*w*z^4)/(a*z^2)^2 = w/a := by
  field_simp

/-- The positive solution for squared bias is unique. -/
theorem identify (r s : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (e : r*(1+2*r)=s*(1+2*s)) : r=s := by
  have t : (r-s)*(1+2*(r+s))=0 := by nlinarith
  rcases mul_eq_zero.mp t with h|h <;> linarith

/-- A signed launch may change normal velocity at fixed centre, or
normal centre at fixed velocity. Both fit inside the half-unit disk. -/
theorem disk (x y : ℝ) :
    4*((x/(1+x^2+y^2))^2+(y/(1+x^2+y^2))^2) ≤ 1 := by
  have p : 0 < 1+x^2+y^2 := by nlinarith [sq_nonneg x,sq_nonneg y]
  field_simp
  nlinarith [sq_nonneg (1-(x^2+y^2))]

/-- Once the shared normal sign is chosen, an affine frame change
commutes with elapsed motion. This is one row of the transformation. -/
theorem motion {ι : Type} [Fintype ι] (R p v : ι → ℝ) (b t : ℝ) :
    b + ∑ i, R i*(p i+t*v i) =
    b + ∑ i, R i*p i + t*∑ i, R i*v i := by
  simp only [mul_add, Finset.sum_add_distrib, Finset.mul_sum, add_assoc]
  congr 2
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- The fourth squared-distance check uses only the three earlier
squared distances, with the last mark at four calibrated intervals. -/
theorem predictRange (a b c : ℝ) :
    let S := fun t : ℝ => a + b*t + c*t^2
    S 4 = 3*S 0 - 8*S 1 + 6*S 2 := by
  dsimp
  ring

/-- A nonzero elementary speed column fixes its mixed partner.
Here m is its nonzero squared norm and b its product with the partner. -/
theorem recoverMixed (m b w y : ℝ) (hm : m ≠ 0) :
    ((y*m+w*b)-w*(2*m*b)/(2*m))/m=y := by
  field_simp
  ring

/-- Every entry perturbation has this bound before double centring. -/
theorem squaredRange (x y e : ℝ) (hn : 0 ≤ x) (hp : 0 ≤ y)
    (h : |y-x| ≤ e) :
    |y^2-x^2| ≤ e*(2*x+e) := by
  rw [sq_sub_sq,abs_mul,abs_of_nonneg (show 0 ≤ y+x by linarith)]
  have he : 0 ≤ e := le_trans (abs_nonneg _) h
  rw [mul_comm (y+x)]
  exact mul_le_mul h (by linarith [(abs_le.mp h).2]) (by linarith) he

assert_no_sorry predictRange
assert_no_sorry recoverMixed
assert_no_sorry squaredRange
assert_no_sorry transfer
assert_no_sorry decode
assert_no_sorry phase
assert_no_sorry identify
assert_no_sorry disk
assert_no_sorry motion

end ReciprocalSeamV4.SeamWindow
