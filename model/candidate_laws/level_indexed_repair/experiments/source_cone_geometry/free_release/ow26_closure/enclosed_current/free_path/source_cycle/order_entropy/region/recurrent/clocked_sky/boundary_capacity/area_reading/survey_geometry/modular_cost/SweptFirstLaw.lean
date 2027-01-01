import Thermodynamics.EinsteinPremiseLink

/-! Entropy on the full finite set of paths seen at one numbered outlet.
The measured change has four entries. All untouched paths remain in both
entropy sums. The reference frequencies and turns are separate inputs. -/

namespace OPH.SweptFirstLaw
open OPH.Thermodynamics

noncomputable def gain : ℝ := 3 * Real.sqrt 3 * Real.log (3 / 2)

noncomputable def sweep (turns : ℝ) : ℝ := Real.sqrt 3 / 18 * turns

theorem gain_pos : 0 < gain := by
  have h : 0 < Real.log (3 / 2) := Real.log_pos (by norm_num)
  unfold gain
  positivity

/-- Paths in row order are 0 direct, 0 via predecessor, successor direct,
and successor via predecessor. Frequencies are per terminal mark. -/
structure Survey (Ω : Type*) where
  a : Ω
  b : Ω
  c : Ω
  d : Ω
  reference : Ω → ℝ
  turns : Ω → ℝ
  faithful : ∀ x, 0 < reference x
  counts : reference a = 6 / 36 ∧ reference b = 2 / 36 ∧
    reference c = 2 / 36 ∧ reference d = 1 / 36
  signed : turns a = 0 ∧ turns b = 1 ∧ turns c = -1 ∧ turns d = 2

namespace Survey

variable {Ω : Type*} [Fintype Ω] [DecidableEq Ω] (s : Survey Ω)

/-- The parameter is a probability increment, with either sign. -/
def Exchange (p : Ω → ℝ) (t : ℝ) : Prop :=
  ∀ x, p x - s.reference x =
    (if x = s.a then t else 0) - (if x = s.b then t else 0) -
    (if x = s.c then t else 0) + (if x = s.d then t else 0)

noncomputable def meanSweep (p : Ω → ℝ) : ℝ :=
  pairing Ω (fun x => sweep (s.turns x)) p

variable {p : Ω → ℝ} {t : ℝ}

theorem mass (move : s.Exchange p t) : ∑ x, p x = ∑ x, s.reference x := by
  apply sub_eq_zero.mp
  rw [← Finset.sum_sub_distrib]
  unfold Exchange at move
  simp [move, Finset.sum_add_distrib, Finset.sum_sub_distrib]

theorem response (move : s.Exchange p t) (w : Ω → ℝ) :
    pairing Ω w (fun x => p x - s.reference x) =
      t * (w s.a - w s.b - w s.c + w s.d) := by
  unfold Exchange at move
  simp [pairing_apply, move, sub_mul, add_mul, ite_mul,
    Finset.sum_add_distrib, Finset.sum_sub_distrib, mul_sub, mul_add]

theorem area_change (move : s.Exchange p t) :
    s.meanSweep p - s.meanSweep s.reference = t * Real.sqrt 3 / 9 := by
  unfold meanSweep
  rw [← map_sub]
  change pairing Ω (fun x => sweep (s.turns x)) (fun x => p x - s.reference x) = _
  rw [s.response move, s.signed.1, s.signed.2.1, s.signed.2.2.1, s.signed.2.2.2]
  unfold sweep
  ring

private theorem log_ratio :
    -Real.log (6 / 36) - -Real.log (2 / 36) - -Real.log (2 / 36) +
      -Real.log (1 / 36) = -Real.log (3 / 2) := by
  have h : Real.log (6 / 36) + Real.log (1 / 36) -
      (Real.log (2 / 36) + Real.log (2 / 36)) = Real.log (3 / 2) := by
    rw [← Real.log_mul (by norm_num) (by norm_num),
        ← Real.log_mul (by norm_num) (by norm_num),
        ← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  linarith

theorem price (move : s.Exchange p t) :
    pairing Ω (fun x => -Real.log (s.reference x)) (fun x => p x - s.reference x)
      = -t * Real.log (3 / 2) := by
  rw [s.response move, s.counts.1, s.counts.2.1, s.counts.2.2.1, s.counts.2.2.2, log_ratio]
  ring

/-- The measured area cancels the linear entropy term for either direction
of this exchange. No relation between area and price on other paths is needed. -/
theorem exact_remainder (move : s.Exchange p t) :
    shannon p - shannon s.reference +
      gain * (s.meanSweep p - s.meanSweep s.reference) = -kl p s.reference := by
  rw [shannon_diff_eq_pairing_sub_kl p s.reference s.faithful,
      s.price move, s.area_change move]
  unfold gain
  have h : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  linear_combination t * Real.log (3 / 2) / 3 * h

/-- First variation in the entropy convention of the finite first law. -/
theorem tangent (move : s.Exchange p t) :
    pairing Ω (fun x => -(1 + Real.log (s.reference x))) (fun x => p x - s.reference x)
      + gain * (s.meanSweep p - s.meanSweep s.reference) = 0 := by
  let δ : MassZero Ω := ⟨fun x => p x - s.reference x, by
    rw [LinearMap.mem_ker, massFunctional_apply, Finset.sum_sub_distrib, s.mass move, sub_self]⟩
  have h := (thermoFirstLawData_passes s.reference (fun _ => 0)
    (fun x => -Real.log (s.reference x)) (fun _ => by ring)).1
  have e : pairing Ω (fun x => -(1 + Real.log (s.reference x))) (fun x => p x - s.reference x)
      = pairing Ω (fun x => -Real.log (s.reference x)) (fun x => p x - s.reference x) :=
    congrArg (fun f : MassZero Ω →ₗ[ℝ] ℝ => f δ) h
  rw [e]
  linarith [s.exact_remainder move, shannon_diff_eq_pairing_sub_kl p s.reference s.faithful]

/-- One nonzero exchange already determines the coefficient in this calibration. -/
theorem unique_gain (move : s.Exchange p t) (ht : t ≠ 0) (g : ℝ)
    (cancels : pairing Ω (fun x => -(1 + Real.log (s.reference x)))
      (fun x => p x - s.reference x) + g * (s.meanSweep p - s.meanSweep s.reference) = 0) :
    g = gain := by
  have h : s.meanSweep p - s.meanSweep s.reference ≠ 0 := by
    rw [s.area_change move]
    exact div_ne_zero (mul_ne_zero ht (by positivity)) (by norm_num)
  apply mul_right_cancel₀ h
  linarith [s.tangent move]

theorem ceiling (move : s.Exchange p t) (hp : ∀ x, 0 ≤ p x) :
    shannon p + gain * s.meanSweep p ≤
      shannon s.reference + gain * s.meanSweep s.reference := by
  have nonneg := kl_nonneg p s.reference hp (fun x => (s.faithful x).le)
    (fun x h => absurd h (ne_of_gt (s.faithful x))) (s.mass move)
  linarith [s.exact_remainder move]

/-- Strict even at an endpoint where a changed path disappears. -/
theorem strict_ceiling (move : s.Exchange p t) (hp : ∀ x, 0 ≤ p x)
    (changed : p ≠ s.reference) :
    shannon p + gain * s.meanSweep p <
      shannon s.reference + gain * s.meanSweep s.reference := by
  obtain ⟨y, hy⟩ := Function.ne_iff.mp changed
  have positive : (∑ x, (p x - s.reference x)) < kl p s.reference := by
    unfold kl
    apply Finset.sum_lt_sum
    · exact fun x _ => klTerm_ge (hp x) (s.faithful x).le
        (fun h => absurd h (ne_of_gt (s.faithful x)))
    · refine ⟨y, Finset.mem_univ y, ?_⟩
      rcases eq_or_lt_of_le (hp y) with h | h
      · rw [← h, klTerm_zero]
        linarith [s.faithful y]
      · exact klTerm_gt h (s.faithful y) hy
  rw [Finset.sum_sub_distrib, s.mass move, sub_self] at positive
  linarith [s.exact_remainder move]

end Survey
end OPH.SweptFirstLaw
