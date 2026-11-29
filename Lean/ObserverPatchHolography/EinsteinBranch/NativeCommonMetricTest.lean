import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A finite forward-wait completion with its readout conditions.
Accretivity, not selfadjointness, is the hypothesis needed to invert the
return map. The spectral quadratic representation and exact native dark
subspace are supplied analytically by the accompanying experiment. -/

namespace OPH.EinsteinBranch.NativeCommonMetricTest

open scoped BigOperators

/-- The real part of a geometric forward-time kernel is positive. -/
theorem geometric_kernel_real_positive (p cosine sine : ℝ)
    (hp : 0 < p) (hpone : p ≤ 1) (hcos : cosine ≤ 1) :
    0 < p * (1 - (1 - p) * cosine) /
      ((1 - (1 - p) * cosine) ^ 2 + ((1 - p) * sine) ^ 2) := by
  have hproduct : (1 - p) * cosine ≤ 1 - p := by
    simpa using mul_le_mul_of_nonneg_left hcos (sub_nonneg.mpr hpone)
  have hpositive : 0 < 1 - (1 - p) * cosine := by linarith
  exact div_pos (mul_pos hp hpositive)
    (add_pos_of_pos_of_nonneg (sq_pos_of_pos hpositive) (sq_nonneg _))

/-- A distinguished native dark block gives the one-ninth coercivity term.
Every other spectral quadratic term has nonnegative real weight. -/
theorem dark_block_lower_bound {ι : Type*} [Fintype ι] [DecidableEq ι]
    (weight form : ι → ℝ) (d : ι) (size : ℝ)
    (hw : ∀ i, 0 ≤ weight i) (hf : ∀ i, 0 ≤ form i)
    (hd : weight d = 1) (hbound : size ^ 2 / 9 ≤ form d) :
    size ^ 2 / 9 ≤ ∑ i, weight i * form i := by
  calc
    _ ≤ form d := hbound
    _ = weight d * form d := by rw [hd, one_mul]
    _ ≤ ∑ i, weight i * form i := Finset.single_le_sum
      (fun i _ => mul_nonneg (hw i) (hf i)) (Finset.mem_univ d)

/-- A cutoff with a recorded zero-score overflow changes the quadratic
bound by at most its geometric tail. -/
theorem cutoff_coercivity (normSquared full truncated tail : ℝ)
    (hfull : normSquared / 9 ≤ full)
    (htail : |full - truncated| ≤ tail * normSquared) :
    (1 / 9 - tail) * normSquared ≤ truncated := by
  have h := (abs_le.mp htail).2
  nlinarith

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A real accretive map has the stated inverse bound without being
selfadjoint in the Hilbert--Schmidt metric. -/
theorem accretive_norm_bound (L : E →ₗ[ℝ] E) (c : ℝ) (hc : 0 < c)
    (h : ∀ x, c * ‖x‖ ^ 2 ≤ inner ℝ x (L x)) (x : E) :
    ‖x‖ ≤ ‖L x‖ / c := by
  have hquad := h x
  have hCS := real_inner_le_norm x (L x)
  by_cases hz : ‖x‖ = 0
  · rw [hz]
    exact div_nonneg (norm_nonneg _) (le_of_lt hc)
  · have hpos : 0 < ‖x‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hz)
    apply (le_div_iff₀ hc).2
    nlinarith

/-- Finite dimension turns the accretivity bound into existence and
uniqueness for every prescribed parked reading. -/
theorem accretive_bijective [FiniteDimensional ℝ E]
    (L : E →ₗ[ℝ] E) (c : ℝ) (hc : 0 < c)
    (h : ∀ x, c * ‖x‖ ^ 2 ≤ inner ℝ x (L x)) : Function.Bijective L := by
  have hinj : Function.Injective L := by
    intro x y hxy
    have hz : L (x - y) = 0 := by simp [map_sub, hxy]
    have bound := accretive_norm_bound L c hc h (x - y)
    rw [hz, norm_zero, zero_div] at bound
    exact sub_eq_zero.mp (norm_eq_zero.mp (le_antisymm bound (norm_nonneg _)))
  exact ⟨hinj, LinearMap.injective_iff_surjective.mp hinj⟩

/-- Two complete banks, one without a flag and one with its signed sharp
Lüders record, recover the Jordan regional density exactly. -/
theorem sharp_flag_jordan_identity {R : Type*} [Ring R] (P C : R) :
    C + (P * C * P - (1 - P) * C * (1 - P)) = P * C + C * P := by
  noncomm_ring

/-- The scalar decoding of those two banks has no finite-strength bias. -/
theorem regional_reading_from_two_banks (unflagged signed regional : ℝ)
    (h : signed = 2 * regional - unflagged) :
    (unflagged + signed) / 2 = regional := by
  linarith

assert_no_sorry geometric_kernel_real_positive
assert_no_sorry dark_block_lower_bound
assert_no_sorry cutoff_coercivity
assert_no_sorry accretive_norm_bound
assert_no_sorry accretive_bijective
assert_no_sorry sharp_flag_jordan_identity
assert_no_sorry regional_reading_from_two_banks
#print axioms geometric_kernel_real_positive
#print axioms dark_block_lower_bound
#print axioms cutoff_coercivity
#print axioms accretive_norm_bound
#print axioms accretive_bijective
#print axioms sharp_flag_jordan_identity
#print axioms regional_reading_from_two_banks

end OPH.EinsteinBranch.NativeCommonMetricTest
