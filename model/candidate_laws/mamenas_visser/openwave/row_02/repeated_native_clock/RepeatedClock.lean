import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.RepeatedClock

open scoped ComplexConjugate InnerProductSpace

/-- Match the held two-lane phase at the detector without changing either
    lane's independently read complex advance. -/
noncomputable def matchedRead (z a b : ℂ) : ℂ :=
  (a + conj z * (z * b)) / 2

/-- Replace the second component of the detector by its negative. -/
noncomputable def oppositeRead (z a b : ℂ) : ℂ :=
  (a - conj z * (z * b)) / 2

/-- A diagonal lane return gives the mean and half-difference in the two
    corresponding receiver ports for every unit input phase. -/
theorem diagonal_return_readings (z a b : ℂ) (unit_phase : Complex.normSq z = 1) :
    matchedRead z a b = (a + b) / 2 ∧ oppositeRead z a b = (a - b) / 2 := by
  have cancelled : conj z * (z * b) = b := by
    rw [← mul_assoc, ← Complex.normSq_eq_conj_mul_self, unit_phase, Complex.ofReal_one,
      one_mul]
  simp only [matchedRead, oppositeRead, cancelled, and_self, eq_self]

/-- When a measured line has the same multiplier at every period,
    its finite sequence of returns is the corresponding power. -/
theorem single_line_recurrence (r : ℂ) (advance : ℕ → ℂ)
    (zero_periods : advance 0 = 1)
    (one_more : ∀ n, advance (n + 1) = advance n * r) :
    ∀ n, advance n = r ^ n := by
  intro n
  induction n with
  | zero => simpa using zero_periods
  | succ n ih => rw [one_more, ih, pow_succ]

/-- A common repeated line advances the matched port by that line's
    power, leaving the opposite port zero for every unit input phase. -/
theorem same_line_phase_independence (z r : ℂ) (n : ℕ)
    (unit_phase : Complex.normSq z = 1) :
    matchedRead z (r ^ n) (r ^ n) = r ^ n ∧ oppositeRead z (r ^ n) (r ^ n) = 0 := by
  obtain ⟨hm, ho⟩ := diagonal_return_readings z (r ^ n) (r ^ n) unit_phase
  constructor
  · rw [hm]
    ring
  · simp [ho]

/-- An average of two different diagonal returns need not be a single
    repeated line. This is its two-period difference from that forecast. -/
theorem two_period_average_gap (a b : ℂ) :
    (a ^ 2 + b ^ 2) / 2 - ((a + b) / 2) ^ 2 = (a - b) ^ 2 / 4 := by
  ring

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- The sign rates of a rebooked pair are fixed by its real exchange
    overlap. A vacant pair left in its previous parity repeats that
    sign, while orthogonal marked placements give equal rates. -/
theorem rebook_sign_weights (original exchanged : E)
    (original_unit : ‖original‖ = 1) (exchanged_unit : ‖exchanged‖ = 1) :
    ‖original + exchanged‖ ^ 2 / 4 =
        (1 + RCLike.re ⟪original, exchanged⟫_ℂ) / 2 ∧
    ‖original - exchanged‖ ^ 2 / 4 =
        (1 - RCLike.re ⟪original, exchanged⟫_ℂ) / 2 := by
  constructor
  · rw [@norm_add_sq ℂ, original_unit, exchanged_unit]
    ring
  · rw [@norm_sub_sq ℂ, original_unit, exchanged_unit]
    ring

end OPH.MamenasVisser.RepeatedClock
