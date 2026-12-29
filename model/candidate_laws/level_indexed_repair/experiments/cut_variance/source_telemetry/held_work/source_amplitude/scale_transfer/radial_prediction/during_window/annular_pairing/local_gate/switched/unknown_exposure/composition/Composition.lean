import Mathlib.Tactic

namespace OPH.ReversedAnnularSource

/-- Two admitted placements and their sign-reversed matched copies. -/
theorem paired_changes (c a d b : ℝ) :
    (((c+a)-(d+b))^2 + ((c-a)-(d-b))^2)/4
      = ((c-d)^2+(a-b)^2)/2 := by ring

/-- The difference of the two signed-arm pair estimators measures the cross term. -/
theorem covariance_changes (c a d b : ℝ) :
    (((c+a)-(d+b))^2 - ((c-a)-(d-b))^2)/4
      = (c-d)*(a-b) := by ring

/-- If every two-point mixture gives ordinary one-sign variance addition,
    at least one component must be constant on the whole admissible menu. -/
theorem universal_quadrature {ι : Type*} (c a : ι → ℝ)
    (h : ∀ i j, (c i - c j)*(a i - a j) = 0) :
    (∀ i j, c i = c j) ∨ (∀ i j, a i = a j) := by
  classical
  by_cases constant : ∀ i j, c i = c j
  · exact Or.inl constant
  · right
    push Not at constant
    obtain ⟨x, y, hxy⟩ := constant
    have agree (i j : ι) (diff : c i ≠ c j) : a i = a j :=
      sub_eq_zero.mp ((mul_eq_zero.mp (h i j)).resolve_left (sub_ne_zero.mpr diff))
    have ref := agree x y hxy
    have each (k : ι) : a k = a x := by
      by_cases hk : c k = c x
      · exact (agree k y (hk ▸ hxy)).trans ref.symm
      · exact agree k x hk
    exact fun i j => (each i).trans (each j).symm

/-- For the measured 1504 null directions, nonnegativity of the two
    placement weights bounds the joint variance at fixed marginals. -/
theorem retained_marginals (u : ℝ) (w4 : 0 ≤ 1/16-u) (w5 : 0 ≤ 1/16+u) :
    3 ≤ 7/2-8*u ∧ 7/2-8*u ≤ 4 ∧
      7/2-8*u = 5/2+2*(1/2-4*u) := by
  constructor
  · linarith
  constructor <;> linarith

end OPH.ReversedAnnularSource
