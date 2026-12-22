import Mathlib.Tactic

namespace OPH.MamenasVisser.LiveAperture

/-- Two source comparisons are quadratic in the unnormalized amplitude.
    An arbitrary terminal read therefore has this form on each real source axis. -/
noncomputable def response (c₀ c₁ c₂ c₃ c₄ t : ℝ) : ℝ :=
  (c₀ + c₁*t + c₂*t^2 + c₃*t^3 + c₄*t^4) / (1+t^2)^2

noncomputable def scaledDifference (f : ℝ → ℝ) (t : ℝ) : ℝ :=
  (1+t^2)^2 * (f t - f (-t)) / (2*t)

theorem quadratic_pair (a b c d e f t : ℝ) :
    ((a + b*t + c*t^2)/(1+t^2))*((d + e*t + f*t^2)/(1+t^2))
      = response (a*d) (a*e+b*d) (a*f+b*e+c*d) (b*f+c*e) (c*f) t := by
  have h : 1 + t^2 ≠ 0 := by positivity
  unfold response
  field_simp
  ring

theorem exact_odd_part (c₀ c₁ c₂ c₃ c₄ t : ℝ) (ht : t ≠ 0) :
    scaledDifference (response c₀ c₁ c₂ c₃ c₄) t = c₁ + c₃*t^2 := by
  unfold scaledDifference response
  rw [show (-t)^2 = t^2 by ring]
  have h : 1 + t^2 ≠ 0 := by positivity
  field_simp
  ring

theorem exact_linear_read (c₀ c₁ c₂ c₃ c₄ : ℝ) :
    (4*scaledDifference (response c₀ c₁ c₂ c₃ c₄) (1/8)
       - scaledDifference (response c₀ c₁ c₂ c₃ c₄) (1/4))/3 = c₁ := by
  rw [exact_odd_part _ _ _ _ _ _ (by norm_num), exact_odd_part _ _ _ _ _ _ (by norm_num)]
  ring

/-- One public binary gate with a source-independent conditional receiver
    gives proportional rows in the differential response matrix. -/
theorem single_flag_determinant (dx dy a b : ℝ) :
    (dx*a)*(dy*b) - (dy*a)*(dx*b) = 0 := by ring

/-- With uniform initially aligned material, the probability of ever leaving
    the quiet history in n source visits is at most n times the single-visit rate. -/
theorem quiet_history_bound (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) (n : ℕ) :
    1 - (1-p)^n ≤ (n:ℝ)*p := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hpow : (1-p)^n ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
    calc
      1 - (1-p)^(n+1) = 1-(1-p)^n + p*(1-p)^n := by rw [pow_succ]; ring
      _ ≤ n*p + p := add_le_add ih (by nlinarith [mul_nonneg hp (sub_nonneg.mpr hpow)])
      _ = ((n+1:ℕ):ℝ)*p := by push_cast; ring

/-- The source occupies exactly one of two sites; the common normalization
    divides each reduced-density element below by two. -/
noncomputable def amplitude (z : ℂ) (i j : Fin 2) : ℂ :=
  if i = 0 ∧ j = 1 then 1 else if i = 1 ∧ j = 0 then z else 0

theorem left_marginal (z : ℂ) (hz : z * star z = 1) (i j : Fin 2) :
    (∑ k : Fin 2, amplitude z i k * star (amplitude z j k)) =
    (if i = j then 1 else 0) := by
  fin_cases i <;> fin_cases j <;> simp [amplitude]
  exact hz

theorem right_marginal (z : ℂ) (hz : z * star z = 1) (i j : Fin 2) :
    (∑ k : Fin 2, amplitude z k i * star (amplitude z k j)) =
    (if i = j then 1 else 0) := by
  fin_cases i <;> fin_cases j <;> simp [amplitude]
  exact hz

/-- Histories are stored newest first. A protocol may use the full previous
    record in choosing its next comparison. -/
def weight {α : Type*} (prob : List α → α → ℝ) : List α → ℝ
  | [] => 1
  | b :: h => weight prob h * prob h b

theorem equal_histories {α : Type*} (a b : List α → α → ℝ)
    (hs : ∀ h i, a h i = b h i) (h : List α) : weight a h = weight b h := by
  induction h with
  | nil => rfl
  | cons i h ih => simp only [weight, ih, hs]

/-- Every remote read on a finite set of histories agrees once its conditional
    law and the independent-stock booking law agree. -/
theorem blind_remote {α : Type*} (H : Finset (List α)) (a b : List α → α → ℝ)
    (r s : List α → ℝ) (hs : ∀ h i, a h i = b h i) (hr : ∀ h, r h = s h) :
    ∑ h ∈ H, weight a h * r h = ∑ h ∈ H, weight b h * s h := by
  apply Finset.sum_congr rfl
  intro h _
  rw [equal_histories a b hs, hr]

end OPH.MamenasVisser.LiveAperture
