import Mathlib

namespace OPH.MamenasVisser.FaceWinding

/-- The two appearances of each seam cancel in the boundary of the closed
surface. k is the branch jump between the measured principal face argument
and the sum of the real link lifts. This is a statement in turns. -/
theorem total_is_integer {Face Edge : Type*} [Fintype Face] [Fintype Edge]
    (inc : Face → Edge → ℤ) (A : Edge → ℝ) (theta : Face → ℝ) (k : Face → ℤ)
    (closed : ∀ e, ∑ f, inc f e = 0)
    (lifts : ∀ f, theta f = (∑ e, (inc f e : ℝ) * A e) + (k f : ℝ)) :
    (∑ f, theta f) = ((∑ f, k f : ℤ) : ℝ) := by
  simp_rw [lifts]
  rw [Finset.sum_add_distrib, Finset.sum_comm]
  have zeroEdges : ∀ e, ∑ f, (inc f e : ℝ) * A e = 0 := by
    intro e
    rw [← Finset.sum_mul]
    have h : (∑ f, (inc f e : ℝ)) = 0 := by exact_mod_cast closed e
    rw [h, zero_mul]
  simp [zeroEdges]

theorem half_is_not_a_closed_charge (k : ℤ) : (k : ℝ) ≠ (1 : ℝ)/2 := by
  intro h
  have two : (2 : ℝ) * (k : ℝ) = 1 := by linarith
  have hZ : (2 : ℤ) * k = 1 := by exact_mod_cast two
  omega

end OPH.MamenasVisser.FaceWinding
