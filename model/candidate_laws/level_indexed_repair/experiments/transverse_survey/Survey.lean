import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith

namespace OPH.TransverseSurvey
open MeasureTheory Set

/-- A fixed instrument may apply an arbitrary local decoder at each selected face.
On this preparation each individual face loses at least one of the two switches. -/
theorem no_face_sum {H W : Type*} (faces : Finset H) (read : H → W → ℝ)
    (a b c d : H → W)
    (blind : ∀ e ∈ faces, (a e = b e ∧ c e = d e) ∨ (a e = c e ∧ b e = d e)) :
    (∑ e ∈ faces, read e (a e)) + (∑ e ∈ faces, read e (d e))
      - (∑ e ∈ faces, read e (b e)) - (∑ e ∈ faces, read e (c e)) = 0 := by
  rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_eq_zero
  intro e he
  rcases blind e he with h | h <;> rw [h.1, h.2] <;> ring

/-- An independent pair of proper shell volumes bounds the intermediate area
assuming its monotonicity in the nominated shell. Constant angular density
and spherical symmetry are unnecessary once the coarea premise is measured. -/
theorem shell_bounds (A V : ℝ → ℝ) (l r u : ℝ) (hl : l < r) (hu : r < u)
    (hA : MonotoneOn A (Icc l u))
    (hi : IntervalIntegrable A volume l r) (hj : IntervalIntegrable A volume r u)
    (vleft : V r - V l = ∫ x in l..r, A x)
    (vright : V u - V r = ∫ x in r..u, A x) :
    (V r - V l) / (r - l) ≤ A r ∧ A r ≤ (V u - V r) / (u - r) := by
  have hr : r ∈ Icc l u := ⟨hl.le, hu.le⟩
  have left := intervalIntegral.integral_mono_on (μ := volume) hl.le hi
    (g := fun _ => A r) intervalIntegrable_const
    (fun x hx => hA ⟨hx.1, hx.2.trans hu.le⟩ hr hx.2)
  have right := intervalIntegral.integral_mono_on (μ := volume) hu.le
    (f := fun _ => A r) intervalIntegrable_const hj
    (fun x hx => hA hr ⟨hl.le.trans hx.1, hx.2⟩ hx.1)
  rw [intervalIntegral.integral_const, smul_eq_mul, ← vleft] at left
  rw [intervalIntegral.integral_const, smul_eq_mul, ← vright] at right
  constructor
  · exact (div_le_iff₀ (sub_pos.mpr hl)).mpr (by simpa [mul_comm] using left)
  · exact (le_div_iff₀ (sub_pos.mpr hu)).mpr (by simpa [mul_comm] using right)

end OPH.TransverseSurvey
