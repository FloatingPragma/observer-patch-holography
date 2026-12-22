import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A range test in any real inner product space. The ranges, station
positions and speed bound are hypotheses of a proposed reading of the records.
The origin, a and b are fixed stations in that reading. -/

namespace Shuttle.Transit.Reach

variable {E : Type*} [NormedAddCommGroup E]

/-- One unit of motion from q can increase its previous upper range by at most one. -/
theorem step (p q a : E) (previous : ‖q - a‖ ≤ 3) (motion : ‖p - q‖ ≤ 1) :
    ‖p - a‖ ≤ 4 := by
  have h := norm_add_le (p - q) (q - a)
  rw [sub_add_sub_cancel] at h
  linarith

variable [InnerProductSpace ℝ E]

/-- Exact remainder for weights j/d, k/d with the denominator cleared. -/
theorem complete (p a b : E) (j k d : ℝ) :
    (j + k - d) * d * ‖p - b‖ ^ 2 + ‖(j + k - d) • p - (k • a - d • b)‖ ^ 2 =
      (j + k - d) * (d * ‖b‖ ^ 2 + j * ‖p‖ ^ 2 + k * (‖p - a‖ ^ 2 - ‖a‖ ^ 2)) +
        ‖k • a - d • b‖ ^ 2 := by
  rw [norm_sub_sq_real p b, norm_sub_sq_real p a,
    norm_sub_sq_real ((j + k - d) • p) _, real_inner_smul_left,
    inner_sub_right, real_inner_smul_right, real_inner_smul_right,
    ← real_inner_self_eq_norm_sq ((j + k - d) • p),
    real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
  ring

/-- The numerator and denominator used in the integer range certificates. -/
theorem scaled (p a b : E) {j k d R S : ℝ}
    (hj : 0 ≤ j) (hk : 0 ≤ k) (hjk : d < j + k)
    (ho : ‖p‖ ^ 2 ≤ R) (ha : ‖p - a‖ ^ 2 ≤ S) :
    (j + k - d) * d * ‖p - b‖ ^ 2 ≤
      (j + k - d) * (d * ‖b‖ ^ 2 + j * R + k * (S - ‖a‖ ^ 2)) + ‖k • a - d • b‖ ^ 2 := by
  have h := le_add_of_nonneg_right (a := (j + k - d) * d * ‖p - b‖ ^ 2)
    (sq_nonneg ‖(j + k - d) • p - (k • a - d • b)‖)
  rw [complete] at h
  exact h.trans (add_le_add
    (mul_le_mul_of_nonneg_left (add_le_add
      (add_le_add le_rfl (mul_le_mul_of_nonneg_left ho hj))
      (mul_le_mul_of_nonneg_left (sub_le_sub ha le_rfl) hk))
      (sub_nonneg.mpr hjk.le)) le_rfl)

/-- Two upper readings at p give an upper bound at a third station. -/
theorem weighted (p a b : E) {j k R S : ℝ}
    (hj : 0 ≤ j) (hk : 0 ≤ k) (hjk : 1 < j + k)
    (ho : ‖p‖ ^ 2 ≤ R) (ha : ‖p - a‖ ^ 2 ≤ S) :
    (j + k - 1) * ‖p - b‖ ^ 2 ≤
      (j + k - 1) * (‖b‖ ^ 2 + j * R + k * (S - ‖a‖ ^ 2)) + ‖k • a - b‖ ^ 2 := by
  simpa only [mul_one, one_mul, one_smul] using scaled p a b hj hk hjk ho ha

/-- A strict lower reading at b above the certified upper limit is impossible.
Take d = 1 for ordinary real weights or use a common positive divisor. -/
theorem excludes (p a b : E) {j k d R S L : ℝ}
    (hj : 0 ≤ j) (hk : 0 ≤ k) (hd : 0 < d) (hjk : d < j + k)
    (ho : ‖p‖ ^ 2 ≤ R) (ha : ‖p - a‖ ^ 2 ≤ S)
    (hl : 0 ≤ L) (far : L < ‖p - b‖)
    (certificate : (j + k - d) * (d * ‖b‖ ^ 2 + j * R + k * (S - ‖a‖ ^ 2)) +
      ‖k • a - d • b‖ ^ 2 ≤ (j + k - d) * d * L ^ 2) : False := by
  have bound := (scaled p a b hj hk hjk ho ha).trans certificate
  exact (not_lt_of_ge bound)
    (mul_lt_mul_of_pos_left (by nlinarith) (mul_pos (sub_pos.mpr hjk) hd))

assert_no_sorry step
assert_no_sorry complete
assert_no_sorry scaled
assert_no_sorry weighted
assert_no_sorry excludes
#print axioms step
#print axioms complete
#print axioms scaled
#print axioms weighted
#print axioms excludes

end Shuttle.Transit.Reach
