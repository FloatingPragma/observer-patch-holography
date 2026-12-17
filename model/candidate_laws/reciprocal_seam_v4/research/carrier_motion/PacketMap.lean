import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.PacketMap
open Matrix Finset

variable {I J : Type*} [Fintype I] [Fintype J]

theorem rowBound (row x : I → ℝ) (r : ℝ) (hx : ∀ i, |x i| ≤ r) :
    |row ⬝ᵥ x| ≤ (∑ i, |row i|)*r := by
  unfold dotProduct
  rw [sum_mul]
  refine (abs_sum_le_sum_abs ..).trans (sum_le_sum fun i _ => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (hx i) (abs_nonneg _)

variable [Nonempty J] [DecidableEq J]

/-- A response within rho of the identity in maximum row sum
controls every input, including the null space. -/
theorem coercive (A : Matrix J J ℝ) (ρ : ℝ)
    (h : ∀ j, ∑ k, |(1-A) j k| ≤ ρ)
    (x : J → ℝ) (r : ℝ) (hr : ∀ i, |(A *ᵥ x) i| ≤ r) (j : J) (hρ : ρ < 1) :
    (1-ρ)*|x j| ≤ r := by
  obtain ⟨a,_,ha⟩ := exists_max_image univ (fun i => |x i|) univ_nonempty
  have mx : ∀ i, |x i| ≤ |x a| := fun i => ha i (mem_univ _)
  have e : |((1-A) *ᵥ x) a| ≤ ρ*|x a| :=
    (rowBound ((1-A) a) x _ mx).trans (mul_le_mul_of_nonneg_right (h a) (abs_nonneg _))
  rw [sub_mulVec, one_mulVec, Pi.sub_apply] at e
  have z : |x a| ≤ |x a - (A *ᵥ x) a| + |(A *ᵥ x) a| := by
    simpa using abs_add_le (x a - (A *ᵥ x) a) ((A *ᵥ x) a)
  refine (mul_le_mul_of_nonneg_left (mx j) (sub_nonneg.mpr hρ.le)).trans ?_
  linarith [hr a]

/-- Z lists physical position and displacement. R is a measured
approximate right inverse with zero column sums. Every allowed offset
of the centre is realized exactly by a strictly positive mixture. -/
theorem positiveBox (Z : Matrix J I ℝ) (R : Matrix I J ℝ)
    (μ : I → ℝ) (t : J → ℝ) (ρ r : ℝ)
    (total : ∑ i, μ i = 1) (zero : ∀ j, ∑ i, R i j = 0)
    (h : ∀ j, ∑ k, |(1-Z*R : Matrix J J ℝ) j k| ≤ ρ) (hρ : ρ < 1)
    (margin : ∀ i, (∑ j, |R i j|)*r < μ i)
    (ht : ∀ j, |t j| ≤ (1-ρ)*r) :
    ∃ w : I → ℝ, (∀ i, 0 < w i) ∧ ∑ i, w i = 1 ∧
      Z *ᵥ w = Z *ᵥ μ + t := by
  have inj : Function.Injective (Z*R).mulVecLin := by
    intro x y he
    have eq : (Z*R) *ᵥ (x-y) = 0 := by
      rw [mulVec_sub]
      exact sub_eq_zero.mpr he
    funext j
    have e := coercive (Z*R) ρ h (x-y) 0 (by simp [eq]) j hρ
    rw [Pi.sub_apply] at e
    by_contra ne
    exact (not_lt.mpr e) (mul_pos (sub_pos.mpr hρ) (abs_pos.mpr (sub_ne_zero.mpr ne)))
  obtain ⟨x,hx⟩ := LinearMap.surjective_of_injective inj t
  change (Z*R) *ᵥ x = t at hx
  have bound : ∀ j, |x j| ≤ r := by
    intro j
    exact le_of_mul_le_mul_left
      (coercive (Z*R) ρ h x _ (by rw [hx]; exact ht) j hρ) (sub_pos.mpr hρ)
  refine ⟨μ + R *ᵥ x, ?_, ?_, ?_⟩
  · intro i
    have v : |(R *ᵥ x) i| < μ i := (rowBound (R i) x r bound).trans_lt (margin i)
    rw [Pi.add_apply]
    linarith [(abs_lt.mp v).1]
  · simp only [Pi.add_apply, sum_add_distrib, total, mulVec, dotProduct]
    rw [sum_comm]
    simp [← sum_mul, zero]
  · rw [mulVec_add, mulVec_mulVec, hx]

/-- Two independent detector cohorts measure twice the normal variance.
Equality of the two-layer means is a separately testable premise. -/
theorem width (h z : ℝ) :
    (z*(1-z)+(1-z)*z)*h^2 / 2 = z*h^2-(z*h)^2 := by ring

omit [DecidableEq J] in
/-- With fewer scalar questions than independent offsets, there are
opposite offsets on the boundary of any box with identical answers.
The common reference reading can be added to both sides. -/
theorem missingDirection (B : Matrix I J ℝ) (few : Fintype.card I < Fintype.card J)
    (r : ℝ) (hr : 0 < r) :
    ∃ v : J → ℝ, (∀ j, |v j| ≤ r) ∧ (∃ j, |v j| = r) ∧ B *ᵥ v = B *ᵥ (-v) := by
  have h : ¬Function.Injective B.mulVecLin := by
    intro hi
    have q := LinearMap.finrank_le_finrank_of_injective hi
    rw [Module.finrank_pi, Module.finrank_pi] at q
    exact (not_le.mpr few) q
  unfold Function.Injective at h
  push Not at h
  obtain ⟨x,y,he,ne⟩ := h
  let z := x-y
  obtain ⟨a,_,ha⟩ := exists_max_image univ (fun i => |z i|) univ_nonempty
  have mx : ∀ i, |z i| ≤ |z a| := fun i => ha i (mem_univ _)
  have hp : 0 < |z a| := by
    by_contra! hn
    apply ne
    funext i
    have hi := abs_eq_zero.mp (le_antisymm ((mx i).trans hn) (abs_nonneg _))
    exact sub_eq_zero.mp hi
  let t := r / |z a|
  have ht : |t| * |z a| = r := by
    rw [abs_of_pos (div_pos hr hp), div_mul_cancel₀ _ hp.ne']
  refine ⟨t • z, ?_, ⟨a, by rw [Pi.smul_apply, smul_eq_mul, abs_mul, ht]⟩, ?_⟩
  · intro i
    rw [Pi.smul_apply, smul_eq_mul, abs_mul]
    exact (mul_le_mul_of_nonneg_left (mx i) (abs_nonneg _)).trans ht.le
  · have hz : B.mulVecLin z = 0 := by
      unfold z
      rw [map_sub, he, sub_self]
    change B.mulVecLin (t • z) = B.mulVecLin (-(t • z))
    rw [map_neg, map_smul, hz, smul_zero, neg_zero]

assert_no_sorry missingDirection
assert_no_sorry positiveBox
assert_no_sorry width

end ReciprocalSeamV4.PacketMap
