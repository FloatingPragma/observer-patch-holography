import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A pointwise estimate for translated unit-ball profiles on the folded guide.
Identification of the terms with the two-centre survey requires its geometry
and reflection assumptions. From the RER Lean directory run
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/FoldedOverlap.lean -/

namespace ReciprocalSeam.FoldedOverlap

/-- The excess from the neighbour two axial offsets away. -/
noncomputable def axial (a x t : ℝ) := max (1-t-4*a^2+4*a*|x|) 0

private theorem axis {a x t : ℝ} (ha : 1/2 ≤ a) (hx : x^2 ≤ t) (ht : t ≤ 1) :
    x^2 ≤ a*|x| + axial a x t / 2 := by
  have bound : |x| ≤ 1 := by
    by_contra! bad
    have h := mul_pos (sub_pos.mpr bad) (show 0 < |x| + 1 by linarith)
    rw [sub_mul, mul_add, ← sq, sq_abs] at h
    linarith
  unfold axial
  rcases le_total |x| a with small | large
  · have h := mul_le_mul_of_nonneg_right small (abs_nonneg x)
    rw [← sq, sq_abs] at h
    linarith only [h, le_max_right (1-t-4*a^2+4*a*|x|) 0]
  have p := mul_le_mul_of_nonneg_right bound (sub_nonneg.mpr large)
  rw [mul_sub, ← sq, sq_abs] at p
  have q := mul_le_mul_of_nonneg_right ha (sub_nonneg.mpr large)
  linarith only [p, q, ht, le_max_left (1-t-4*a^2+4*a*|x|) 0]

private theorem both {u v w : ℝ} (hp : |u+v| ≤ w) (hm : |u-v| ≤ w) :
    |u| + |v| ≤ w := by
  obtain ⟨p, q⟩ := abs_le.mp hp
  obtain ⟨r, s⟩ := abs_le.mp hm
  rcases le_total 0 u with hu | hu <;> rcases le_total 0 v with hv | hv
  · rw [abs_of_nonneg hu, abs_of_nonneg hv]
    exact q
  · rw [abs_of_nonneg hu, abs_of_nonpos hv]
    linarith
  · rw [abs_of_nonpos hu, abs_of_nonneg hv]
    linarith
  · rw [abs_of_nonpos hu, abs_of_nonpos hv]
    linarith

/-- Only the two axial lower bounds and the unit support enter this inequality. -/
theorem overlap {a b x y z t : ℝ} (ha : 1/2 ≤ a) (hb : 1/2 ≤ b)
    (he : t = x^2 + y^2 + z^2) (ht : t ≤ 1) :
    t/2 - z^2 ≤ max (2*|a*x+b*y| - t) 0 / 2 + max (2*|a*x-b*y| - t) 0 +
      (axial a x t + axial b y t) / 2 := by
  have ax := axis ha (show x^2 ≤ t by linarith [sq_nonneg y, sq_nonneg z]) ht
  have ay := axis hb (show y^2 ≤ t by linarith [sq_nonneg x, sq_nonneg z]) ht
  let u := 2*|a*x+b*y| - t
  let v := 2*|a*x-b*y| - t
  have h : |a*x| + |b*y| ≤ t/2 + max u 0 / 2 + max v 0 := by
    apply both
    · have p := le_max_left u 0
      unfold u at *
      linarith only [p, le_max_right v 0]
    · have p := le_max_left v 0
      have q := le_max_right v 0
      unfold v at *
      linarith only [p, q, le_max_right u 0]
  rw [abs_mul, abs_mul, abs_of_nonneg (show 0 ≤ a by linarith),
    abs_of_nonneg (show 0 ≤ b by linarith)] at h
  unfold u v at h
  linarith only [ax, ay, he, h]

assert_no_sorry overlap

end ReciprocalSeam.FoldedOverlap
