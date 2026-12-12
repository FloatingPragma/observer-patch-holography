import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Repeated

/-- Both changes are relative to the opening. The second is read after
exchange. The weak inequality retains the flag on the blank. -/
noncomputable def flag (first second : ℝ) : Bool := decide (|first| ≤ |second|)

theorem rescale {c : ℝ} (hc : c ≠ 0) (x y : ℝ) :
    flag (c*x) (c*y) = flag x y := by
  simp [flag, abs_mul, mul_le_mul_iff_right₀ (abs_pos.mpr hc)]

/-- Blank, smaller first, larger first. This is the original equality
table at zero and whole, repeated for both private coins. -/
theorem table {x y : ℝ} (h : |x| < |y|) :
    flag 0 0 = true ∧ flag x y = true ∧ flag y x = false := by
  simp [flag, h.le, not_le.mpr h]

theorem quarters {d : ℝ} (hd : d ≠ 0) :
    flag 0 0 = true ∧ flag (d/4) (3*d/4) = true ∧ flag (3*d/4) (d/4) = false := by
  apply table
  rw [abs_div, abs_div, abs_mul]
  norm_num
  linarith [abs_pos.mpr hd]

section Adaptive

variable {A O S T : Type}

/-- A policy reads the past outcomes in chronological order. Each outcome
map updates an unnormalized input, whose final weight gives the probability
of the specified finite transcript. -/
def probability (step : A → O → S → S) (weight : S → ℝ) (policy : List O → A)
    (past : List O) (s : S) : List O → ℝ
  | [] => weight s
  | o :: rest => probability step weight policy (past ++ [o]) (step (policy past) o s) rest

/-- On a common representation take g = id. Equality of weights alone
at the first read is insufficient for this induction. -/
theorem adaptive {step : A → O → S → S} {step' : A → O → T → T}
    {weight : S → ℝ} {weight' : T → ℝ} (g : S → T)
    (same : ∀ a o s, g (step a o s) = step' a o (g s))
    (mass : ∀ s, weight s = weight' (g s))
    (policy : List O → A) (past : List O) (s : S) (history : List O) :
    probability step weight policy past s history =
      probability step' weight' policy past (g s) history := by
  induction history generalizing past s with
  | nil => exact mass s
  | cons o rest ih => rw [probability, probability, ← same, ih]

end Adaptive

assert_no_sorry rescale
assert_no_sorry table
assert_no_sorry quarters
assert_no_sorry adaptive

end ReciprocalSeam.Repeated
