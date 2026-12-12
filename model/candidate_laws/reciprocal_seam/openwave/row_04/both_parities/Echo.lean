import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Group all other number records in the vector z, of norm at most
their total weight r. The two selected record vectors have norm one. -/
namespace ReciprocalSeam.OW04.BothParities

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem pair_error (x y z : E) (p q r : ℝ)
    (hx : ‖x‖ = 1) (hy : ‖y‖ = 1) (hz : ‖z‖ ≤ r)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hs : p + q + r = 1) :
    p*q*dist x y ^ 2 ≤ (p+q) * (1 - ‖p • x + q • y + z‖ ^ 2) := by
  have hu : ‖p • x + q • y + z‖ ≤ ‖p • x + q • y‖ + r :=
    le_trans (norm_add_le _ _) (add_le_add le_rfl hz)
  have hr : 0 ≤ r := le_trans (norm_nonneg _) hz
  have he : ‖p • x + q • y‖ ^ 2 + p*q*dist x y ^ 2 = (p+q)^2 := by
    rw [norm_add_sq_real, dist_eq_norm, norm_sub_sq_real, real_inner_smul_left,
      real_inner_smul_right, norm_smul, norm_smul, Real.norm_eq_abs,
      Real.norm_eq_abs, abs_of_nonneg hp, abs_of_nonneg hq, hx, hy]
    ring
  have ht := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hu 2)
    (add_nonneg hp hq)
  have iden (a : ℝ) : (p+q)*(1-(a+r)^2) =
      (p+q)^2-a^2 + r*(a-(p+q))^2 := by
    rw [show r = 1-(p+q) by linarith]
    ring
  linarith [iden ‖p • x + q • y‖, mul_nonneg hr (sq_nonneg (‖p • x + q • y‖ - (p+q)))]

omit [InnerProductSpace ℝ E] in
theorem same_record (x y : E) (p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : p*q*dist x y ^ 2 ≤ 0) : x = y := by
  by_contra hne
  exact (not_lt.mpr h) (mul_pos (mul_pos hp hq) (pow_pos (dist_pos.mpr hne) _))

assert_no_sorry pair_error
assert_no_sorry same_record
end ReciprocalSeam.OW04.BothParities
