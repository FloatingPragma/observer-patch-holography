import Mathlib

namespace NativeFieldAperture

/-- Changing the comparison probability by less than the recorded margin
preserves the actual comparison bit on the same draw. -/
theorem same_bit (draw p q : ℝ) (margin : |q - p| < |draw - p|) :
    (draw < q) ↔ (draw < p) := by
  by_cases old : draw < p
  · have h : draw - p < 0 := sub_neg.mpr old
    rw [abs_of_neg h] at margin
    have bound := neg_abs_le (q - p)
    have now : draw < q := by linarith
    simp [old, now]
  · have h : 0 ≤ draw - p := sub_nonneg.mpr (le_of_not_gt old)
    rw [abs_of_nonneg h] at margin
    have bound := le_abs_self (q - p)
    have now : ¬ draw < q := by linarith
    simp [old, now]

/-- Unit overlap magnitudes give a one-Lipschitz comparison probability.
The overlap change itself is bounded by the source change against a unit
reference, so the local guard can be propagated through unitary turns. -/
theorem overlap_probability_lipschitz (a b : ℝ)
    (a0 : 0 ≤ a) (b0 : 0 ≤ b) (a1 : a ≤ 1) (b1 : b ≤ 1) :
    |((1 - a ^ 2) / 2) - ((1 - b ^ 2) / 2)| ≤ |a - b| := by
  have algebra : (1 - a ^ 2) / 2 - (1 - b ^ 2) / 2 =
      (b - a) * ((a + b) / 2) := by ring
  rw [algebra, abs_mul, abs_sub_comm b a, abs_of_nonneg (by linarith : 0 ≤ (a + b) / 2)]
  nlinarith [mul_nonneg (abs_nonneg (a - b)) (show 0 ≤ 1 - (a + b) / 2 by linarith)]

/-- The observed transcript for a local schedule with fresh draws at each
step. Every step returns the recorded comparison and the next preparation. -/
def transcript {S Draw Word : Type*} (book : S → Draw → Word × S)
    (start : S) : List Draw → List Word
  | [] => []
  | draw :: later =>
      (book start draw).1 :: transcript book (book start draw).2 later

/-- If each booked turn preserves the margin and the receiver preparation,
the fixed-bit argument extends to the whole finite transcript. -/
theorem preserved_transcript {S Draw Word : Type*}
    (book : S → Draw → Word × S) (guard : S → S → Prop)
    (preserved : ∀ a b d, guard a b →
      (book a d).1 = (book b d).1 ∧ guard (book a d).2 (book b d).2)
    (draws : List Draw) (a b : S) (initial : guard a b) :
    transcript book a draws = transcript book b draws := by
  induction draws generalizing a b with
  | nil => rfl
  | cons draw later ih =>
      have step := preserved a b draw initial
      simp only [transcript, List.cons.injEq]
      exact ⟨step.1, ih _ _ step.2⟩

/-- A cold pickup's calibrated work is phase even. Its signed midpoint,
which changes under source reversal, must be a separate record. -/
theorem reverse_keeps_pickup_work (midpoint : ℚ) :
    (-midpoint)^2 / 2 = midpoint^2 / 2 := by
  ring

end NativeFieldAperture
