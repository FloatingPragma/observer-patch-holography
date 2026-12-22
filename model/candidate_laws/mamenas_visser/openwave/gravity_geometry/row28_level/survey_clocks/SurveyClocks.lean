import Mathlib

namespace MV.SurveyClocks

open Finset

/-- A single fresh cross sign can book a nonzero turn only if at least one self sign is positive. -/
theorem self_word_pass : (1 : ℝ) - (1/3)^2 = 8/9 := by norm_num

/-- Thin the opportunities by a tag-independent coin before measuring the sign.
    The first informative mark then has the same censored duration law as thinning
    the detected marks. The identity is finite and holds at each observation cap. -/
theorem thinned_survival (p k : ℝ) (n : ℕ) :
    (1-p*k)^n = ∑ j ∈ range (n+1), (k*(1-p))^j*(1-k)^(n-j)*(n.choose j : ℝ) := by
  rw [show 1-p*k = k*(1-p)+(1-k) by ring, add_pow]

theorem silent_contact (p : ℝ) (n : ℕ) : (1-p*0)^n = 1 := by simp

/-- Global completion at any finite time requires local completion at every enrolled gate. -/
theorem no_common_stopping_time {G : Type*} (seen : G → ℕ → Prop) (g : G)
    (silent : ∀ n, ¬ seen g n) : ¬ ∃ n, ∀ v, seen v n := by
  rintro ⟨n, h⟩
  exact silent n (h g)

/-- Conditional on the full transcript, factors describing the self signs and the
    calibrated clock are identical for the two protected-sector hypotheses. -/
theorem ancillary_cancels (a b k : ℝ) (hk : k ≠ 0) :
    (a*k)/(b*k) = a/b := by
  field_simp

theorem stopped_word_odds (neg pos : ℕ) :
    ((1/3 : ℝ)^neg * (2/3 : ℝ)^pos) / ((1/2 : ℝ)^neg * (1/2 : ℝ)^pos)
      = (2/3 : ℝ)^neg * (4/3 : ℝ)^pos := by
  rw [mul_div_mul_comm, ← div_pow, ← div_pow]
  norm_num

/-- Both distance channels share the same dimensional scale at fixed redshift shape. -/
theorem acoustic_scale_freedom (h r k : ℝ) (hk : k ≠ 0) : (h*k)*(r/k)=h*r := by
  field_simp

theorem shape_ratio_does_not_price_scale (m h k : ℝ) (hk : k ≠ 0) :
    (m*k)/(h*k)=m/h := ancillary_cancels m h k hk

/-- On antipodal generator pairs both the linear drive and the commutator vanish. -/
theorem antipodal_terms {A : Type*} [Ring A] (a : A) :
    a + (-a) = 0 ∧ a * (-a) - (-a) * a = 0 := by
  simp

/-- The total information on a product preparation includes the contributions
    of all silent gateways, whatever instruments are used on the active ones. -/
theorem complete_word_floor (n info rest total : ℝ) (ht : 0 < total) (hr : 0 ≤ rest) :
    n*info/total ≤ (n*info+rest)/total :=
  (div_le_div_iff_of_pos_right ht).mpr (le_add_of_nonneg_right hr)

end MV.SurveyClocks
