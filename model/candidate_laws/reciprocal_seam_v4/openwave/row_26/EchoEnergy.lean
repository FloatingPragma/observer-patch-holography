import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite shell comparisons. The normalized weights, calibrated lapse range
and inequalities on radial measurements are assumptions of the application.
The finite proof uses only pairwise agreement of the order of X and N * U. -/

namespace ReciprocalSeam.EchoEnergy

variable {ι : Type*} [Fintype ι]

/-- Weighted Chebyshev inequality with unit mean on the first variable. -/
theorem ordered_mean (w X Y : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 1)
    (unit : ∑ i, w i * X i = 1)
    (ordered : ∀ i j, 0 ≤ (X i - X j) * (Y i - Y j)) :
    (∑ i, w i * Y i) ≤ ∑ i, w i * X i * Y i := by
  have row (i : ι) : 0 ≤ X i * Y i - X i * (∑ j, w j * Y j) - Y i +
      ∑ j, w j * X j * Y j := by
    calc
      0 ≤ ∑ j, w j * ((X i - X j) * (Y i - Y j)) :=
        Finset.sum_nonneg fun j _ => mul_nonneg (hw j) (ordered i j)
      _ = ∑ j, (X i * Y i * w j - X i * (w j * Y j) - Y i * (w j * X j) +
          w j * X j * Y j) := by
            refine Finset.sum_congr rfl fun j _ => ?_
            ring
      _ = _ := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
            ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, norm, unit, mul_one, mul_one]
  have total : 0 ≤ (∑ i, w i * X i * Y i) - (∑ i, w i * Y i) -
      (∑ i, w i * Y i) + ∑ i, w i * X i * Y i := by
    calc
      0 ≤ ∑ i, w i * (X i * Y i - X i * (∑ j, w j * Y j) - Y i +
          ∑ j, w j * X j * Y j) := Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (row i)
      _ = ∑ i, (w i * X i * Y i - w i * X i * (∑ j, w j * Y j) - w i * Y i +
          w i * (∑ j, w j * X j * Y j)) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            ring
      _ = _ := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
            ← Finset.sum_mul, ← Finset.sum_mul, unit, norm, one_mul, one_mul]
  linarith only [total]

/-- With unit radial average X, volume reading I, echo B and energy J,
the pointwise and pairwise bounds give three ceilings and a product test. -/
theorem echo_energy (w X N U : ι → ℝ) (z yR I B J : ℝ)
    (hw : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 1)
    (hx : ∀ i, 0 ≤ X i) (unit : ∑ i, w i * X i = 1)
    (floor : ∀ i, 1 ≤ N i) (cap : ∀ i, N i ≤ z)
    (hu : ∀ i, 0 < U i) (radial : ∀ i, 1 ≤ N i * U i)
    (ordered : ∀ i j, 0 ≤ (X i - X j) * (N i * U i - N j * U j))
    (volume : I = ∑ i, w i * X i * U i)
    (echo : B = ∑ i, w i * z * U i / N i)
    (energy : J = (∑ i, w i * ((U i + 1 / U i) / 2)) - yR) :
    (∑ i, w i * U i) ≤ z * I ∧ B ≤ z^2 * I ∧ J ≤ z * (1 + I) / 2 - yR ∧
    (0 ≤ J → J * B ≤ z^2 * I * (z * (1 + I) / 2 - yR)) := by
  obtain ⟨i, _, _⟩ := Finset.exists_ne_zero_of_sum_ne_zero
    (show (∑ i, w i) ≠ 0 by rw [norm]; exact one_ne_zero)
  have hz : 0 ≤ z := (zero_le_one.trans (floor i)).trans (cap i)
  have mean : (∑ i, w i * U i) ≤ z * I := by
    calc
      _ ≤ ∑ i, w i * (N i * U i) := Finset.sum_le_sum fun i _ =>
        mul_le_mul_of_nonneg_left (le_mul_of_one_le_left (hu i).le (floor i)) (hw i)
      _ ≤ ∑ i, w i * X i * (N i * U i) :=
        ordered_mean w X (fun i => N i * U i) hw norm unit ordered
      _ ≤ ∑ i, z * (w i * X i * U i) := by
        refine Finset.sum_le_sum fun i _ => ?_
        rw [← mul_assoc, mul_comm (w i * X i) (N i), mul_assoc]
        exact mul_le_mul_of_nonneg_right (cap i) (mul_nonneg (mul_nonneg (hw i) (hx i)) (hu i).le)
      _ = _ := by rw [← Finset.mul_sum, volume]
  have positive : ∀ i, 0 ≤ w i * z * U i :=
    fun i => mul_nonneg (mul_nonneg (hw i) hz) (hu i).le
  have hb : 0 ≤ B := by
    rw [echo]
    exact Finset.sum_nonneg fun i _ => div_nonneg (positive i) (zero_le_one.trans (floor i))
  have be : B ≤ z^2 * I := by
    calc
      B ≤ ∑ i, z * (w i * U i) := by
        rw [echo]
        refine Finset.sum_le_sum fun i _ => ?_
        rw [← mul_assoc z, mul_comm z]
        exact div_le_self (positive i) (floor i)
      _ ≤ z * (z * I) := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left mean hz
      _ = _ := by ring
  have je : J ≤ z * (1 + I) / 2 - yR := by
    rw [energy]
    apply sub_le_sub_right
    calc
      _ ≤ ∑ i, ((w i * U i + w i * z) / 2) := by
        refine Finset.sum_le_sum fun i _ => ?_
        rw [← mul_div_assoc, mul_add]
        have hi : 1 / U i ≤ z := ((div_le_iff₀ (hu i)).mpr (radial i)).trans (cap i)
        exact div_le_div_of_nonneg_right
          (add_le_add le_rfl (mul_le_mul_of_nonneg_left hi (hw i))) (by norm_num)
      _ ≤ _ := by
        simp_rw [div_eq_mul_inv]
        rw [← Finset.sum_mul, Finset.sum_add_distrib, ← Finset.sum_mul, norm]
        linarith only [mean]
  refine ⟨mean, be, je, fun hj => ?_⟩
  rw [mul_comm (z^2 * I)]
  exact mul_le_mul je be hb (hj.trans je)

assert_no_sorry ordered_mean
assert_no_sorry echo_energy

end ReciprocalSeam.EchoEnergy
