import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
One locked horizontal bond in a regular periodic triangular chart.
The geometry supplies the three directions, the Foster sum, bond symmetry
and the gradient representing a unit dipole. These hypotheses are kept
separate from the energy minimization and optical density calculation.
-/
namespace OPH.ReciprocalSeam.Angular

noncomputable section

variable {ι : Type*} [Fintype ι]

def energy (v : ι → ℝ) : ℝ := ∑ i, (v i)^2

def pairing (u v : ι → ℝ) : ℝ := ∑ i, u i * v i

/-- For gradients of the periodic corrector and unit dipole, the pairing
is the corrector drop at the chosen edge. A lock cancels the affine drop p. -/
theorem rayleigh (v z : ι → ℝ) (p R : ℝ) (hR : 0 < R)
    (hz : energy z = R) (hv : pairing z v = -p) :
    p^2 / R ≤ energy v := by
  have h : 0 ≤ ∑ i, (R * v i + p * z i)^2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have id : (∑ i, (R * v i + p * z i)^2) =
      R^2 * energy v + (2*R*p) * pairing z v + p^2 * energy z := by
    unfold energy pairing
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [id, hz, hv] at h
  apply (div_le_iff₀ hR).mpr
  apply le_of_mul_le_mul_left _ hR
  linarith

/-- The minimizing correction is itself a multiple of the dipole gradient. -/
theorem attained (z : ι → ℝ) (p R : ℝ) (hR : 0 < R)
    (hz : energy z = R) :
    let v := fun i => (-p / R) * z i
    pairing z v = -p ∧ energy v = p^2 / R := by
  dsimp
  have hp : pairing z (fun i => (-p / R) * z i) = (-p / R) * energy z := by
    unfold pairing energy
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  have he : energy (fun i => (-p / R) * z i) = (-p / R)^2 * energy z := by
    unfold energy
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [hp, he, hz]
  constructor <;> field_simp

/-- The cross term vanishes for a periodic gradient against the affine part. -/
theorem excess (a v : ι → ℝ) (hav : pairing a v = 0) :
    energy (fun i => a i + v i) - energy a = energy v := by
  have h : energy (fun i => a i + v i) =
      energy a + 2 * pairing a v + energy v := by
    unfold pairing energy
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [h, hav]
  ring

theorem directions (p q : ℝ) :
    p^2 + ((p + Real.sqrt 3*q)/2)^2 + ((-p + Real.sqrt 3*q)/2)^2 =
      3/2 * (p^2 + q^2) := by
  have h : (Real.sqrt 3)^2 = 3 := Real.sq_sqrt (by norm_num)
  linear_combination q^2 / 2 * h

theorem foster (N R : ℝ) (hN : 1 < N) (hsum : 3*N*R = N-1) :
    R = (N-1)/(3*N) ∧ 0 < R := by
  have e : R = (N-1)/(3*N) := by
    apply (eq_div_iff (by positivity : 3*N ≠ 0)).mpr
    linarith
  exact ⟨e, e.symm ▸ (div_pos (sub_pos.mpr hN) (by positivity))⟩

/-- The cost is per old area, which stays N after the two weights add. -/
theorem stiffness (N h R p q : ℝ) (hN : 1 < N) (hsum : 3*N*R = N-1) :
    h^2 / N * (N * (3/2 * (p^2 + q^2)) + p^2 / R) =
    h^2 * (3/2 * (p^2 + q^2) + 3 * p^2 / (N-1)) := by
  rw [(foster N R hN hsum).1]
  have h1 : 0 < N-1 := sub_pos.mpr hN
  field_simp

def ratio (N : ℝ) : ℝ := Real.sqrt ((N-1)/(N+1))

/-- Square root of the ratio of the two determinants in orthonormal axes. -/
theorem density (N h : ℝ) (hN : 1 < N) (hh : 0 < h) :
    Real.sqrt ((h^2 * (3/2))^2 /
        ((h^2 * (3/2 + 3/(N-1))) * (h^2 * (3/2)))) = ratio N := by
  unfold ratio
  congr 1
  have h1 : 0 < N-1 := sub_pos.mpr hN
  field_simp
  ring

/-- The total calibrated loss has an explicit one-over-N error bound. -/
theorem loss_bounds (N : ℝ) (hN : 1 < N) :
    1 - 1/N ≤ N * (1 - ratio N) ∧ N * (1 - ratio N) ≤ 1 := by
  have h0 : 0 < N := by linarith
  have hm : 0 < N-1 := sub_pos.mpr hN
  have hr : 0 ≤ ratio N := Real.sqrt_nonneg _
  have hs : ratio N ^ 2 = (N-1)/(N+1) := Real.sq_sqrt (by positivity)
  have lo : (N-1)/N ≤ ratio N := by
    apply (sq_le_sq₀ (by positivity) hr).mp
    rw [hs]
    field_simp
    nlinarith
  have hi : ratio N ≤ N/(N+1) := by
    apply (sq_le_sq₀ hr (by positivity)).mp
    rw [hs]
    field_simp
    nlinarith
  have hbound : 1 - 1/N ≤ N * (1 - N/(N+1)) := by
    field_simp
    nlinarith
  refine ⟨hbound.trans (mul_le_mul_of_nonneg_left (sub_le_sub_left hi 1) h0.le), ?_⟩
  have hd := (div_le_iff₀ h0).mp lo
  linarith

assert_no_sorry rayleigh
assert_no_sorry attained
assert_no_sorry excess
assert_no_sorry directions
assert_no_sorry foster
assert_no_sorry stiffness
assert_no_sorry density
assert_no_sorry loss_bounds

end
end OPH.ReciprocalSeam.Angular
