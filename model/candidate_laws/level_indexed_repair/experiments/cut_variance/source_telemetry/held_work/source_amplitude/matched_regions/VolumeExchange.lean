import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.VolumeExchange

/-- The two equally weighted source pairs have the same additive mean. -/
theorem equal_means (v₁ v₂ w₁ w₂ : ℝ) :
    ((v₁+w₁) + (v₂+w₂))/2 = ((v₁+w₂) + (v₂+w₁))/2 := by ring

/-- A difference in both local volumes changes the second moment of the union. -/
theorem second_moment_difference (v₁ v₂ w₁ w₂ : ℝ) :
    ((v₁+w₁)^2 + (v₂+w₂)^2)/2 - ((v₁+w₂)^2 + (v₂+w₁)^2)/2 =
      (v₁-v₂)*(w₁-w₂) := by ring

/-- In row order (v₁+w₁,v₂+w₂) and column order (v₁+w₂,v₂+w₁),
the diagonal cells each cost |w₁-w₂| and the other two each cost |v₁-v₂|. -/
theorem cell_distances (v₁ v₂ w₁ w₂ : ℝ) :
    |(v₁+w₁)-(v₁+w₂)| = |w₁-w₂| ∧ |(v₂+w₂)-(v₂+w₁)| = |w₁-w₂| ∧
    |(v₁+w₁)-(v₂+w₁)| = |v₁-v₂| ∧ |(v₂+w₂)-(v₁+w₂)| = |v₁-v₂| := by
  rw [show (v₁+w₁)-(v₁+w₂) = w₁-w₂ by ring,
      show (v₂+w₂)-(v₂+w₁) = w₂-w₁ by ring,
      show (v₁+w₁)-(v₂+w₁) = v₁-v₂ by ring,
      show (v₂+w₂)-(v₁+w₂) = v₂-v₁ by ring, abs_sub_comm w₂ w₁, abs_sub_comm v₂ v₁]
  exact ⟨rfl,rfl,rfl,rfl⟩

/-- Equal marginals force both diagonal transport weights to θ/2 and both
off-diagonal weights to (1-θ)/2. The fourth marginal follows from the other three. -/
theorem coupling_form {a b c d : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (row₁ : a+b=1/2) (row₂ : c+d=1/2) (col₁ : a+c=1/2) :
    ∃ θ : ℝ, 0 ≤ θ ∧ θ ≤ 1 ∧ a=θ/2 ∧ b=(1-θ)/2 ∧ c=(1-θ)/2 ∧ d=θ/2 := by
  refine ⟨2*a, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- For diagonal distance p and off-diagonal distance q the least mean
absolute discrepancy across all couplings of the four arms is min p q. -/
theorem least_mean_distance (p q : ℝ) :
    IsLeast {z : ℝ | ∃ θ : ℝ, 0 ≤ θ ∧ θ ≤ 1 ∧ z=θ*p+(1-θ)*q} (min p q) := by
  constructor
  · rcases le_total p q with h | h
    · exact ⟨1, by norm_num, by norm_num, by simp [min_eq_left h]⟩
    · exact ⟨0, by norm_num, by norm_num, by simp [min_eq_right h]⟩
  · rintro z ⟨θ, h₀, h₁, rfl⟩
    have hp := mul_nonneg h₀ (sub_nonneg.mpr (min_le_left p q))
    have hq := mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr (min_le_right p q))
    nlinarith only [hp,hq]

/-- The least uniform bound is the same. A distance contributes to the
bound only when its cell carries positive mass. -/
theorem least_uniform_distance (p q : ℝ) :
    IsLeast {z : ℝ | ∃ θ : ℝ, 0 ≤ θ ∧ θ ≤ 1 ∧ (0 < θ → p ≤ z) ∧ (θ < 1 → q ≤ z)}
      (min p q) := by
  constructor
  · rcases le_total p q with h | h
    · exact ⟨1, by norm_num, by norm_num, fun _ => (min_eq_left h).ge, by norm_num⟩
    · exact ⟨0, by norm_num, by norm_num, by norm_num, fun _ => (min_eq_right h).ge⟩
  · rintro z ⟨θ, _, _, hp, hq⟩
    rcases lt_or_ge 0 θ with h | h
    · exact (min_le_left p q).trans (hp h)
    · exact (min_le_right p q).trans (hq (by linarith))

/-- Exact equality under a suitable pairing requires at least one of the
two local volume readings to be constant across its two observed classes. -/
theorem exact_volume_match (v₁ v₂ w₁ w₂ : ℝ) :
    min |w₁-w₂| |v₁-v₂| = 0 ↔ w₁=w₂ ∨ v₁=v₂ := by
  constructor
  · intro hz
    rcases le_total |w₁-w₂| |v₁-v₂| with h | h
    · rw [min_eq_left h, abs_eq_zero, sub_eq_zero] at hz
      exact Or.inl hz
    · rw [min_eq_right h, abs_eq_zero, sub_eq_zero] at hz
      exact Or.inr hz
  · rintro (rfl | rfl) <;> simp [abs_nonneg]

#print axioms equal_means
#print axioms second_moment_difference
#print axioms cell_distances
#print axioms coupling_form
#print axioms least_mean_distance
#print axioms least_uniform_distance
#print axioms exact_volume_match

end OPH.VolumeExchange
