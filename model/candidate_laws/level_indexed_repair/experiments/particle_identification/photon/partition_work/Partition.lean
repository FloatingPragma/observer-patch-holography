import Mathlib.Tactic

/-!
Three calibrated output meters report additive work on a common scale, after
witnessed commissioning payments have been subtracted. Each named slot directs
its fixed signed contribution to the selected port. Taking a difference of
two proposed slot-work lists also satisfies this model. Pair balance is a
condition on the recorded assignments and their enrollment weights.
-/

namespace OPH.ThreePortWork

variable {I A : Type*} [Fintype I] [Fintype A]

/-- Inner products of three unit vectors spaced by one third of a turn. -/
private noncomputable def kernel (p q : Fin 3) : ℝ := if p = q then 1 else -(1/2)

/-- Work received at one port, in a single run. -/
noncomputable def meter (r : I → ℝ) (port : I → Fin 3) (p : Fin 3) : ℝ :=
  ∑ j, if port j = p then r j else 0

private noncomputable def projection (r : I → ℝ) (port : I → Fin 3) (p : Fin 3) : ℝ :=
  ∑ j, r j * kernel p (port j)

private theorem meter_projection (r : I → ℝ) (port : I → Fin 3) (p : Fin 3) :
    projection r port p = (3 * meter r port p - ∑ j, r j) / 2 := by
  simp only [projection, meter, Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.sum_div]
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : p = port j
  · simp [kernel, h]
    ring
  · simp [kernel, h, Ne.symm h]
    ring

private theorem group_ports (r : I → ℝ) (port : I → Fin 3) (f : Fin 3 → ℝ) :
    (∑ j, r j * f (port j)) = ∑ p, meter r port p * f p := by
  simp only [meter, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  simp [ite_mul]

/-- The three meter readings account for the batch on every assignment. -/
theorem total_work (r : I → ℝ) (port : I → Fin 3) :
    (∑ j, r j) = meter r port 0 + meter r port 1 + meter r port 2 := by
  simpa [Fin.sum_univ_three] using group_ports r port (fun _ => 1)

/-- The actual three-meter statistic in the independent reader. -/
def imbalance (x y z : ℝ) : ℝ := x^2 + y^2 + z^2 - (x*y + x*z + y*z)

private theorem meter_square (r : I → ℝ) (port : I → Fin 3) :
    imbalance (meter r port 0) (meter r port 1) (meter r port 2) =
      ∑ j, r j * projection r port (port j) := by
  rw [group_ports]
  simp only [Fin.sum_univ_three, meter_projection, total_work r port, imbalance]
  ring

variable (w : A → ℝ) (port : A → I → Fin 3)
variable (norm : ∑ a, w a = 1)
variable (balance : ∀ i j, i ≠ j →
  (∑ a, if port a i = port a j then w a else 0) = 1/3)

include norm balance in
omit [Fintype I] in
open scoped Classical in
private theorem kernel_mean (i j : I) :
    ∑ a, w a * kernel (port a i) (port a j) = if i = j then 1 else 0 := by
  classical
  by_cases ij : i = j
  · subst j
    simpa [kernel] using norm
  · rw [if_neg ij]
    have term (a : A) : w a * kernel (port a i) (port a j) =
        (3 * (if port a i = port a j then w a else 0) - w a) / 2 := by
      by_cases h : port a i = port a j <;> simp [kernel, h] <;> ring
    simp_rw [term]
    rw [← Finset.sum_div, Finset.sum_sub_distrib, ← Finset.mul_sum, balance i j ij, norm]
    norm_num

private theorem interchange (w : A → ℝ) (r : I → ℝ) (k : A → I → ℝ) :
    (∑ a, w a * ∑ j, r j * k a j) = ∑ j, r j * ∑ a, w a * k a j := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun a _ => by ring

include norm balance in
private theorem slot_mean (r : I → ℝ) (i : I) :
    ∑ a, w a * projection r (port a) (port a i) = r i := by
  classical
  unfold projection
  rw [interchange]
  simp_rw [kernel_mean w port norm balance]
  simp

include norm balance in
/-- The setting book and final three meters recover the contribution of each slot. -/
theorem slot_work (r : I → ℝ) (i : I) :
    ∑ a, w a * ((3 * meter r (port a) (port a i) -
      (meter r (port a) 0 + meter r (port a) 1 + meter r (port a) 2)) / 2) = r i := by
  simpa only [← total_work, ← meter_projection] using slot_mean w port norm balance r i

include norm balance in
/-- The mean observed squared imbalance is the sum of the individual squared works. -/
theorem mean_square (r : I → ℝ) :
    (∑ a, w a * imbalance (meter r (port a) 0) (meter r (port a) 1)
      (meter r (port a) 2)) = ∑ i, r i ^ 2 := by
  simp_rw [meter_square]
  rw [interchange]
  simp_rw [slot_mean w port norm balance]
  simp only [pow_two]

include norm balance in
/-- Exact zero on balanced settings rules out any nonzero fixed slot difference. -/
theorem zero_slots (r : I → ℝ)
    (zero : (∑ a, w a * imbalance (meter r (port a) 0) (meter r (port a) 1)
      (meter r (port a) 2)) = 0) : ∀ i, r i = 0 := by
  rw [mean_square w port norm balance] at zero
  intro i
  have term := (Finset.sum_eq_zero_iff_of_nonneg
    (s := Finset.univ) (fun j _ => sq_nonneg (r j))).mp zero i (Finset.mem_univ i)
  exact sq_eq_zero_iff.mp term

end OPH.ThreePortWork
