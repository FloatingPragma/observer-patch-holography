import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Signed finite contrasts of squared Euclidean norms under an affine map.
Vectors and matrices are given by their coordinates. The moment identities
are the only assumptions on the sample, with no sign condition on α or w.
-/

namespace Thread.Balance

open Finset

variable {I : Type*} (s : Finset I) (w : I → ℝ) (x : I → Fin 3 → ℝ)

theorem affine (g : Fin 3 → ℝ) (b : ℝ) :
    ∑ i ∈ s, w i * ((∑ j, g j * x i j) + b) =
      (∑ j, g j * ∑ i ∈ s, w i * x i j) + (∑ i ∈ s, w i) * b := by
  simp only [mul_add, sum_add_distrib, mul_sum, sum_mul]
  rw [sum_comm]
  exact congrArg (· + ∑ i ∈ s, w i * b)
    (sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring)

variable (α : ℝ)
  (constant : ∑ i ∈ s, w i = 0)
  (linear : ∀ j, ∑ i ∈ s, w i * x i j = 0)
  (quadratic : ∀ j k, ∑ i ∈ s, w i * x i j * x i k = if j = k then α else 0)

include constant linear quadratic in
theorem row (g : Fin 3 → ℝ) (b : ℝ) :
    ∑ i ∈ s, w i * ((∑ j, g j * x i j) + b)^2 = α * ∑ j, (g j)^2 := by
  let f := fun i => (∑ j, g j * x i j) + b
  have zero : ∑ i ∈ s, w i * f i = 0 := by
    unfold f
    rw [affine]
    simp [constant, linear]
  have cross (j : Fin 3) : ∑ i ∈ s, w i * f i * x i j = α * g j := by
    calc
      _ = ∑ i ∈ s, (w i * x i j) * f i := sum_congr rfl fun _ _ => by ring
      _ = α * g j := by
        unfold f
        rw [affine]
        simp only [linear, quadratic, mul_ite]
        simp [mul_comm]
  calc
    _ = ∑ i ∈ s, (w i * f i) * f i := sum_congr rfl fun _ _ => by unfold f; ring
    _ = (∑ j, g j * ∑ i ∈ s, w i * f i * x i j) + (∑ i ∈ s, w i * f i) * b :=
      affine s (fun i => w i * f i) x g b
    _ = α * ∑ j, (g j)^2 := by
      simp only [cross, zero, zero_mul, add_zero, mul_sum]
      exact sum_congr rfl fun _ _ => by ring

include constant linear quadratic in
/-- The contrast removes the offset and leaves α times the squared Frobenius norm. -/
theorem contrast (G : Fin 3 → Fin 3 → ℝ) (b : Fin 3 → ℝ) :
    ∑ i ∈ s, w i * ∑ k, ((∑ j, G k j * x i j) + b k)^2 =
      α * ∑ k, ∑ j, (G k j)^2 := by
  simp only [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro k _
  simpa only [mul_sum] using row s w x α constant linear quadratic (G k) (b k)

theorem trace_bound (G : Fin 3 → Fin 3 → ℝ) :
    (∑ i, G i i)^2 ≤ 3 * ∑ i, ∑ j, (G i j)^2 := by
  have diag : (∑ i, (G i i)^2) ≤ ∑ i, ∑ j, (G i j)^2 :=
    sum_le_sum fun i _ => single_le_sum (fun j _ => sq_nonneg (G i j)) (mem_univ i)
  have cs := sum_sq_le_sum_mul_sum_of_sq_eq_mul
    (r := fun i => G i i) (f := fun _ => (1 : ℝ)) (g := fun i => (G i i)^2) univ
    (fun _ _ => zero_le_one) (fun i _ => sq_nonneg (G i i)) (fun _ _ => by simp)
  norm_num at cs
  exact cs.trans (mul_le_mul_of_nonneg_left diag (by norm_num))

assert_no_sorry affine
assert_no_sorry row
assert_no_sorry contrast
assert_no_sorry trace_bound

#print axioms affine
#print axioms row
#print axioms contrast
#print axioms trace_bound

end Thread.Balance
