import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Fin
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.SixReceivers

private def sq (a b : ℝ) := (a-b)^2

/-- Under the measured-coordinate mean-value relation, the outward
displacement at a rim observer is twice its position minus both neighbours.
The excess of six outward squared lengths over six rim squared lengths. -/
def excess (a b c d e f : ℝ) :=
  (2*a-f-b)^2 + (2*b-a-c)^2 + (2*c-b-d)^2 + (2*d-c-e)^2 +
  (2*e-d-f)^2 + (2*f-e-a)^2 -
  (sq a b + sq b c + sq c d + sq d e + sq e f + sq f a)

theorem excess_identity (a b c d e f : ℝ) :
    excess a b c d e f =
      ((a+d)-(b+e))^2 + ((b+e)-(c+f))^2 + ((c+f)-(a+d))^2 +
      2*(a-b+c-d+e-f)^2 := by
  unfold excess sq
  ring

theorem excess_nonneg (a b c d e f : ℝ) : 0 ≤ excess a b c d e f := by
  rw [excess_identity]
  positivity

private theorem affine_arms (a b c d e f : ℝ) (h : excess a b c d e f = 0) :
    e-a = (b-a)+2*(f-a) ∧ (3*d-c-e)-a = 3*(b-a)+3*(f-a) := by
  rw [excess_identity] at h
  have hx : ((a+d)-(b+e))^2 = 0 := by
    nlinarith [sq_nonneg ((b+e)-(c+f)), sq_nonneg ((c+f)-(a+d)), sq_nonneg (a-b+c-d+e-f),
      sq_nonneg ((a+d)-(b+e))]
  have hy : ((b+e)-(c+f))^2 = 0 := by
    nlinarith [sq_nonneg ((a+d)-(b+e)), sq_nonneg ((b+e)-(c+f)),
      sq_nonneg ((c+f)-(a+d)), sq_nonneg (a-b+c-d+e-f)]
  have hz : (a-b+c-d+e-f)^2 = 0 := by
    nlinarith [sq_nonneg ((a+d)-(b+e)), sq_nonneg ((b+e)-(c+f)),
      sq_nonneg ((c+f)-(a+d)), sq_nonneg (a-b+c-d+e-f)]
  have h1 := (sq_eq_zero_iff).mp hx
  have h2 := (sq_eq_zero_iff).mp hy
  have h3 := (sq_eq_zero_iff).mp hz
  constructor <;> linarith

private theorem one_coord (a b c d e f : ℝ) (h : excess a b c d e f = 0) :
    sq a e - sq e (3*d-c-e) = 3*(sq a f - sq a b) := by
  obtain ⟨left, right⟩ := affine_arms a b c d e f h
  unfold sq
  rw [show a-e = -((b-a)+2*(f-a)) by linarith,
      show e-(3*d-c-e) = -(2*(b-a)+(f-a)) by linarith]
  ring

/-- For positions in any finite Cartesian dimension, one equality of aggregate
second moments propagates a local squared-range difference to the far ranges.
The outward terminal beside d has position 3 d - c - e. -/
theorem remote_range_contrast {n : ℕ} (a b c d e f : Fin n → ℝ)
    (balance : ∑ k, excess (a k) (b k) (c k) (d k) (e k) (f k) = 0) :
    ∑ k, ((a k-e k)^2 - (e k-(3*d k-c k-e k))^2) =
      3 * ∑ k, ((a k-f k)^2 - (a k-b k)^2) := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k hk
  have hi := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => excess_nonneg (a i) (b i) (c i) (d i) (e i) (f i))).mp balance k hk
  exact one_coord _ _ _ _ _ _ hi

/-- The determinant in every observed two-coordinate projection of the
distant triangle equals minus three times that of the local triangle. -/
theorem triangle_projection {n : ℕ} (a b c d e f : Fin n → ℝ)
    (balance : ∑ k, excess (a k) (b k) (c k) (d k) (e k) (f k) = 0)
    (i j : Fin n) :
    (e i-a i)*(3*d j-c j-e j-a j) - (e j-a j)*(3*d i-c i-e i-a i) =
      -3*((b i-a i)*(f j-a j) - (b j-a j)*(f i-a i)) := by
  have localArms (k : Fin n) := affine_arms _ _ _ _ _ _
    ((Finset.sum_eq_zero_iff_of_nonneg
      (fun k _ => excess_nonneg (a k) (b k) (c k) (d k) (e k) (f k))).mp
        balance k (Finset.mem_univ _))
  rw [(localArms i).1, (localArms j).1, (localArms i).2, (localArms j).2]
  ring

/-- Summing squared projected double areas over ordered axis pairs gives
eight times triangle area squared. The two areas have ratio three whenever
the local triangle has nonzero area; the identity includes degeneracies. -/
theorem triangle_square_area {n : ℕ} (a b c d e f : Fin n → ℝ)
    (balance : ∑ k, excess (a k) (b k) (c k) (d k) (e k) (f k) = 0) :
    ∑ i, ∑ j, ((e i-a i)*(3*d j-c j-e j-a j) -
                (e j-a j)*(3*d i-c i-e i-a i))^2 =
      9 * ∑ i, ∑ j, ((b i-a i)*(f j-a j) - (b j-a j)*(f i-a i))^2 := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  rw [triangle_projection a b c d e f balance i j]
  ring

end OPH.SixReceivers
