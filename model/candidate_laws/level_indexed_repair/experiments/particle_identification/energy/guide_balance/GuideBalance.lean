import Mathlib.Tactic

/- A, B are consecutive mass differences, X, Y consecutive components of
   exit proper velocities. K is the signed common joint-minus-serial guide
   response selected by the equal local-book comparisons. -/
theorem recoil_cycle_zero (A B X Y K : ℝ)
    (h₁ : A * X = K) (h₂ : B * Y = K) (h₃ : (A + B) * (X + Y) = K) :
    K = 0 := by
  have h : (A + B)^2 * K = A * B * K := calc
    (A + B)^2 * K = (A + B) * (B * (A * X) + A * (B * Y)) := by
      rw [h₁, h₂]; ring
    _ = A * B * ((A + B) * (X + Y)) := by ring
    _ = A * B * K := by rw [h₃]
  have hp : K * (A^2 + A*B + B^2) = 0 := by linear_combination h
  rcases mul_eq_zero.mp hp with hk | hq
  · exact hk
  · have ha : A = 0 := by nlinarith [sq_nonneg (A+2*B), sq_nonneg A]
    simpa [ha] using h₁.symm

/- A separating scalar component suffices. Every nonconstant collection of
   exit velocity vectors has such a component in a frame of finite dimension. -/
theorem recoil_three_inertias (a b c x y z K : ℝ)
    (h₁ : (a-b)*(y-x) = K) (h₂ : (b-c)*(z-y) = K)
    (h₃ : (a-c)*(z-x) = K) (sep : x ≠ y ∨ y ≠ z) :
    a = b ∧ b = c := by
  have hk := recoil_cycle_zero (a-b) (b-c) (y-x) (z-y) K h₁ h₂ (by
    convert h₃ using 1
    ring)
  rw [hk] at h₁ h₂ h₃
  have eq_of_product {m n u v : ℝ} (h : (m-n)*(v-u)=0) (ne : u ≠ v) : m=n := by
    rcases mul_eq_zero.mp h with h | h
    · linarith
    · exact (ne (by linarith)).elim
  by_cases hxy : x = y
  · subst y
    have hn : x ≠ z := sep.resolve_left (by simp)
    have e₂ := eq_of_product h₂ hn
    have e₃ := eq_of_product h₃ hn
    exact ⟨e₃.trans e₂.symm, e₂⟩
  · have e₁ := eq_of_product h₁ hxy
    by_cases hyz : y = z
    · subst z
      exact ⟨e₁, e₁.symm.trans (eq_of_product h₃ hxy)⟩
    · exact ⟨e₁, eq_of_product h₂ hyz⟩
