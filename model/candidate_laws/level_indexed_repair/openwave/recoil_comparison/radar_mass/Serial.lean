import Mathlib

/-! One projectile strikes A, B and A, the third target being fresh or having
a measured initial longitudinal coast. All components are in units of M_A. -/

namespace OPH.SerialRecoil

/-- A target at a measured initial Doppler factor a recoils at b. Positive
and negative longitudinal components in its own mass unit begin at (a,1/a).
The unchanged projectile admits a transparent and a nontrivial branch. -/
theorem moving_branch {u v a b f g : ℝ} (ha : 0 < a) (hb : 0 < b)
    (changed : b ≠ a) (plus : f + b = u + a) (minus : g + 1/b = v + 1/a)
    (shell : f*g = u*v) : b*(1+a*v) = a+u := by
  have hf : f = u+a-b := by linarith
  have hg : g = v+1/a-1/b := by linarith
  rw [hf, hg] at shell
  field_simp at shell
  have product : (b-a)*(b*(1+a*v)-(a+u)) = 0 := by
    linear_combination -shell
  exact sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (sub_ne_zero.mpr changed))

/-- The next pulse travels in the reversed coordinate orientation. For a
moving incident target the factor multiplying its old minus component is a*b. -/
theorem outgoing_components {u v a b f g : ℝ} (ha : 0 < a) (hb : 0 < b)
    (law : b*(1+a*v) = a+u) (plus : f+b = u+a) (minus : g+1/b = v+1/a) :
    g = u/(a*b) ∧ f = a*b*v := by
  constructor
  · apply (eq_div_iff (mul_pos ha hb).ne').mpr
    field_simp at minus
    nlinarith [law]
  · nlinarith [law]

/-- P is the product of the previous recoil factors for fresh intervening
target(s). For A, B, A, P = d*s. The third target's initial factor is a. -/
theorem calibrated_residual {u v P d t a : ℝ} (hp : 0 < P)
    (first : d*(1+v) = 1+u) (returning : t*(1+a*P*v) = a+u/P) :
    a+(d-1)/P-t = v*(a*P*t-d/P) := by
  field_simp at returning ⊢
  nlinarith [first, returning]

theorem coefficient_positive {P d t a : ℝ} (hd : 1 < d) (hp : d ≤ P)
    (ht : 1 < t) (ha : 1 ≤ a) : 0 < a*P*t-d/P := by
  have hp0 : 0 < P := by linarith
  have hdP : d/P ≤ 1 := (div_le_one hp0).mpr hp
  have hpt : 1 < P*t := one_lt_mul_of_lt_of_le (lt_of_lt_of_le hd hp) ht.le
  have hmore : P*t ≤ a*(P*t) := le_mul_of_one_le_left (le_trans zero_le_one hpt.le) ha
  linarith [mul_assoc a P t]

theorem recover {u v P d t a : ℝ} (hp : 0 < P) (positive : 0 < a*P*t-d/P)
    (first : d*(1+v) = 1+u) (returning : t*(1+a*P*v) = a+u/P) :
    v = (a+(d-1)/P-t)/(a*P*t-d/P) ∧ u = d*(1+v)-1 := by
  exact ⟨(eq_div_iff positive.ne').mpr (calibrated_residual hp first returning).symm, by linarith⟩

/-- B's rest energy relative to that of the repeated species. -/
theorem intermediate_mass {u v d s m : ℝ} (hs : 1 < s)
    (turn : s*(m+d*v) = m+u/d) : m = (u/d-s*d*v)/(s-1) := by
  apply (eq_div_iff (sub_pos.mpr hs).ne').mpr
  linarith [turn]

end OPH.SerialRecoil
