import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! From an observer's joint contrast limit to a sum over apertures.
The flux, area, energy and optical identifications are hypotheses. -/

namespace Shuttle.Aperture

/-- Each home may have its own unknown offset, constant across its cuts. -/
theorem offset {H T : Type*} (homes : Finset H) (cuts : Finset T)
    (w f : H × T → ℝ) (b : H → ℝ)
    (centred : ∀ h ∈ homes, ∑ t ∈ cuts, w (h,t) = 0) :
    (∑ i ∈ homes ×ˢ cuts, w i * (f i + b i.1)) =
    ∑ i ∈ homes ×ˢ cuts, w i * f i := by
  simp_rw [mul_add, Finset.sum_add_distrib]
  suffices (∑ i ∈ homes ×ˢ cuts, w i * b i.1) = 0 by rw [this, add_zero]
  rw [Finset.sum_product]
  refine Finset.sum_eq_zero fun h hh => ?_
  change (∑ t ∈ cuts, w (h,t) * b h) = 0
  rw [← Finset.sum_mul, centred h hh, zero_mul]

variable {ι : Type*}

/-- The lower limit is on one signed contrast of flux means. -/
theorem flux (s : Finset ι) (w f : ι → ℝ) (L B : ℝ) (pos : 0 < L)
    (measured : L ≤ ∑ i ∈ s, w i * f i) (norm : ∑ i ∈ s, w i ^ 2 = B) :
    L^2 ≤ B * ∑ i ∈ s, f i ^ 2 := by
  rw [← norm]
  exact (pow_le_pow_left₀ pos.le measured 2).trans (Finset.sum_mul_sq_le_sq_mul_sq s w f)

/-- E and F use the same area measure. F is the mean over six null
directions at each aperture, before summing over homes and cuts. -/
theorem source {s : Finset ι} {f : ι → ℝ} {L B : ℝ}
    (a E F : ι → ℝ) (A κ : ℝ) (norm : 0 < B) (cap : 0 < A) (coupling : 0 < κ)
    (signal : L^2 ≤ B * ∑ i ∈ s, f i ^ 2)
    (area : ∀ i ∈ s, 0 < a i ∧ a i ≤ A)
    (electric : ∀ i ∈ s, f i ^ 2 / (2*a i) ≤ E i)
    (null : ∀ i ∈ s, (4*κ/3) * E i ≤ F i) :
    L^2 / (2*A*B) ≤ ∑ i ∈ s, E i ∧
    (4*κ/3) * (L^2 / (2*A*B)) ≤ ∑ i ∈ s, F i := by
  have two : (0 : ℝ) < 2 := by norm_num
  have point (i : ι) (hi : i ∈ s) : f i ^ 2 ≤ (2*A) * E i := by
    obtain ⟨ha, hA⟩ := area i hi
    have e := electric i hi
    have pos := mul_pos two ha
    have nonneg := (div_nonneg (sq_nonneg (f i)) pos.le).trans e
    exact ((div_le_iff₀' pos).mp e).trans
      (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hA two.le) nonneg)
  have sum := Finset.sum_le_sum point
  rw [← Finset.mul_sum] at sum
  have total : L^2 / (2*A*B) ≤ ∑ i ∈ s, E i := by
    apply (div_le_iff₀' (mul_pos (mul_pos two cap) norm)).mpr
    exact (signal.trans (mul_le_mul_of_nonneg_left sum norm.le)).trans_eq (by ring)
  have light := Finset.sum_le_sum null
  rw [← Finset.mul_sum] at light
  have hk : 0 ≤ 4*κ/3 := div_nonneg (mul_nonneg (by norm_num) coupling.le) (by norm_num)
  exact ⟨total, (mul_le_mul_of_nonneg_left total hk).trans light⟩

assert_no_sorry offset
assert_no_sorry flux
assert_no_sorry source
#print axioms offset
#print axioms flux
#print axioms source

end Shuttle.Aperture
