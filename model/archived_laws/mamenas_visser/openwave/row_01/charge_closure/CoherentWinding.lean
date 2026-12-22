import Mathlib

namespace OPH.MamenasVisser.CoherentWinding

/-- Overlap of two spin-half representatives of measured unit directions. -/
noncomputable def halfOverlap (a b : ℂ × ℂ) : ℂ := star a.1 * b.1 + star a.2 * b.2

/-- The symmetric tensor square in the product basis, with the equal middle
components written together. This is the circular spin-one ray. -/
noncomputable def oneOverlap (a b : ℂ × ℂ) : ℂ :=
  star (a.1 * a.1) * (b.1 * b.1) +
  2 * star (a.1 * a.2) * (b.1 * b.2) +
  star (a.2 * a.2) * (b.2 * b.2)

theorem overlap_square (a b : ℂ × ℂ) : oneOverlap a b = halfOverlap a b ^ 2 := by
  simp only [oneOverlap, halfOverlap, star_mul]
  ring

theorem cyclic_square (a b c : ℂ × ℂ) :
    oneOverlap a b * oneOverlap b c * oneOverlap c a =
    (halfOverlap a b * halfOverlap b c * halfOverlap c a)^2 := by
  simp only [overlap_square]
  ring

/-- In turns, the principal argument of the square doubles the area phase
and may wrap once. A matched observer supplies each face relation and the
ambient closed-surface degree. -/
theorem summed_wrap {F : Type*} [Fintype F] (w area : F → ℝ) (wrap : F → ℤ) (d : ℤ)
    (closed_degree : ∑ f, area f = (d : ℝ))
    (squared : ∀ f, w f = 2 * area f - (wrap f : ℝ)) :
    ∑ f, w f = 2 * (d : ℝ) - ((∑ f, wrap f : ℤ) : ℝ) := by
  simp_rw [squared]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, closed_degree]
  norm_cast

theorem coarse_unit_has_wrap (degree wrap : ℤ) (h : 2*degree-wrap = 1) :
    wrap ≠ 0 := by omega

theorem no_half_on_closed_axis_surface (degree : ℤ) : 2*degree ≠ 1 := by omega

end OPH.MamenasVisser.CoherentWinding
