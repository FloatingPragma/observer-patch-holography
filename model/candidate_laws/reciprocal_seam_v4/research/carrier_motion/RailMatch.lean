import Mathlib.Order.Interval.Finset.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailMatch

/-- A bijection with a uniform one-sided error gives the same bound
on the corresponding ordered statistics, even in the presence of ties. -/
theorem ordered {n : ℕ} (x y : Fin n → ℝ) (hx : Monotone x) (hy : Monotone y)
    (p : Equiv.Perm (Fin n)) (e : ℝ) (close : ∀ i, x i ≤ y (p i) + e)
    (k : Fin n) : x k ≤ y k + e := by
  by_contra! h
  have sub : (Finset.Iic k).image p.symm ⊆ Finset.Iio k := by
    intro i hi
    obtain ⟨j, hj, rfl⟩ := Finset.mem_image.mp hi
    apply Finset.mem_Iio.mpr
    by_contra! hg
    have H := close (p.symm j)
    rw [p.apply_symm_apply] at H
    exact (not_le_of_gt h) ((hx hg).trans (H.trans
      (add_le_add_left (hy (Finset.mem_Iic.mp hj)) e)))
  have H := Finset.card_le_card sub
  rw [Finset.card_image_of_injective _ p.symm.injective, Fin.card_Iic, Fin.card_Iio] at H
  exact Nat.not_succ_le_self _ H

/-- For a proposed site or visit correspondence the sup discrepancy
cannot decrease below the sorted discrepancy. Sorted pairing attains it. -/
theorem sortedMatches {n : ℕ} (x y : Fin n → ℝ) (hx : Monotone x) (hy : Monotone y)
    (e : ℝ) :
    (∃ p : Equiv.Perm (Fin n), ∀ i, |x i - y (p i)| ≤ e) ↔
      ∀ i, |x i - y i| ≤ e := by
  constructor
  · rintro ⟨p, h⟩ k
    rw [abs_sub_le_iff]
    constructor
    · apply sub_le_iff_le_add'.mpr
      exact ordered x y hx hy p e (fun i =>
        sub_le_iff_le_add'.mp ((abs_sub_le_iff.mp (h i)).1)) k
    · apply sub_le_iff_le_add'.mpr
      refine ordered y x hy hx p.symm e ?_ k
      intro i
      have H := (abs_sub_le_iff.mp (h (p.symm i))).2
      rw [p.apply_symm_apply] at H
      exact sub_le_iff_le_add'.mp H
  · exact fun h => ⟨Equiv.refl _, h⟩

assert_no_sorry ordered
assert_no_sorry sortedMatches

end ReciprocalSeamV4.RailMatch
