import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.MeanVolume

/-- ae and ao are proper face areas in common units. Heights are normal
heights on the two sides summed. The signed mean volume change times 24
is the sum of the eight differences of the area-height products. -/
theorem area_weighted_shortening (ae ao he ho : Fin 8 → ℝ) (j : Fin 8)
    (tied : ∀ i, i ≠ j → ao i = ae i) :
    (∑ i, ao i * (he i - ho i)) +
      (∑ i, (ao i * ho i - ae i * he i)) = (ao j - ae j) * he j := by
  rw [← Finset.sum_add_distrib]
  calc
    _ = ∑ i : Fin 8, (ao i - ae i) * he i := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    _ = _ := by
      apply Finset.sum_eq_single j
      · intro i _ hij
        rw [tied i hij, sub_self, zero_mul]
      · simp

/-- One mean-volume equality suffices. No equality of volumes pair by
pair or of the eight initial heights is used. -/
theorem some_height_shortens (ae ao he ho : Fin 8 → ℝ) (j : Fin 8)
    (tied : ∀ i, i ≠ j → ao i = ae i) (growth : ae j < ao j)
    (height : 0 < he j) (area : ∀ i, 0 ≤ ao i)
    (mean_volume : (∑ i, (ao i * ho i - ae i * he i)) = 0) :
    ∃ i, ho i < he i := by
  have total := area_weighted_shortening ae ao he ho j tied
  rw [mean_volume, add_zero] at total
  by_contra! none
  have upper : (∑ i, ao i * (he i - ho i)) ≤ 0 :=
    Finset.sum_nonpos (fun i _ => mul_nonpos_of_nonneg_of_nonpos (area i) (sub_nonpos.mpr (none i)))
  have lower := mul_pos (sub_pos.mpr growth) height
  linarith

end OPH.MeanVolume
