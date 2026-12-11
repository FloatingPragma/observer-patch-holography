import Mathlib.Tactic

/-! A matched-volume rim comparison for the eight supported source openings.
The opening census and the reference entropy slope are checked in `check.py`.
The inputs below are the expectations of an independently calibrated reader
on each sharp opening. A nonlinear estimator of pooled records needs its own
first variation before these identities apply. -/

namespace FourWordRim

noncomputable def armMean (x : Fin 4 → ℝ) : ℝ := (∑ i, x i) / 4

noncomputable def sourceSlope (off diag : Fin 4 → ℝ) : ℝ :=
  ((∑ i, off i) - ∑ i, diag i) / 132

theorem arm_difference (off diag : Fin 4 → ℝ) :
    armMean off - armMean diag = 33 * sourceSlope off diag := by
  unfold armMean sourceSlope
  ring

/-- Testing the arm difference is equivalent to testing the original
stationarity residual, including the rescaling of the experimental error. -/
theorem matched_rim_test (off diag : Fin 4 → ℝ) (η ε : ℝ) :
    |Real.log 2 / 66 + η * sourceSlope off diag| ≤ ε ↔
    |Real.log 2 / 2 + η * (armMean off - armMean diag)| ≤ 33 * ε := by
  rw [arm_difference]
  have he : Real.log 2 / 2 + η * (33 * sourceSlope off diag) =
      33 * (Real.log 2 / 66 + η * sourceSlope off diag) := by ring
  rw [he, abs_mul, abs_of_pos (show (0 : ℝ) < 33 by norm_num)]
  constructor <;> intro h <;> linarith

/-- A calibrated detector fed only identically distributed retained histories
has exactly zero contrast, for every response function on those histories. -/
theorem equal_history_reader {H : Type*} [Fintype H]
    (p q : H → ℝ) (response : H → ℝ) (same : ∀ h, p h = q h) :
    (∑ h, p h * response h) - (∑ h, q h * response h) = 0 := by
  rw [show p = q from funext same, sub_self]

/-- At a fixed optical geometry a parked source enters through the initial
field. Subtract the pilot's silent twin after any number of linear updates
and the complete unrounded difference is independent of that initial field.
The signed drives may vary at every step. Apply this up to each common reply
decision, then apply it again with that reply included in the drive. -/
def driven {V : Type*} [AddCommGroup V] (step : ℕ → V →+ V)
    (drive : ℕ → V) (initial : V) : ℕ → V
  | 0 => initial
  | n + 1 => step n (driven step drive initial n + drive n)

theorem parked_source_cancels {V : Type*} [AddCommGroup V] (step : ℕ → V →+ V)
    (drive : ℕ → V) (initial : V) (n : ℕ) :
    driven step drive initial n - driven step (fun _ => 0) initial n =
      driven step drive 0 n := by
  induction n with
  | zero => simp [driven]
  | succ n ih =>
    simp only [driven, add_zero, map_add]
    rw [← ih, map_sub]
    abel

end FourWordRim
