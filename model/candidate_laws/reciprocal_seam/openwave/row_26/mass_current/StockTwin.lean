import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.MassCurrent

/-- A bipartite sign D anticommutes with the centered real flight generator.
Every odd Taylor coefficient of the propagator thus changes sign. -/
theorem staggered_power {R : Type*} [Ring R] (D H : R)
    (flip : D * H = -H * D) (n : ℕ) :
    D * H ^ n = (-H) ^ n * D := by
  induction n with
  | zero => simp
  | succ n ih =>
    simp only [pow_succ]
    rw [← mul_assoc, ih, mul_assoc, flip, ← mul_assoc]

/-- For an arbitrary sequence of recorded outcomes, preservation of the
amplitude pairing for each selected branch propagates to the joint probability.
The branch choices may include any instruments selected by the common history. -/
theorem word_probability {A O : Type*} (paired : A → A → Prop)
    (step : O → A → A) (prob : A → ℝ)
    (same : ∀ a b, paired a b → prob a = prob b)
    (respects : ∀ o a b, paired a b → paired (step o a) (step o b))
    (word : List O) : ∀ a b, paired a b →
    prob (word.foldl (fun v o => step o v) a) =
    prob (word.foldl (fun v o => step o v) b) := by
  induction word with
  | nil => exact same
  | cons o os ih =>
    intro a b hab
    exact ih _ _ (respects o a b hab)

/-- Two independently weighed sources on the same cuts cannot supply a positive
universal gravity normalization if their measured enclosing fluxes coincide. -/
theorem flux_reversal_test {g m₁ m₂ f : ℝ} (m : m₁ ≠ m₂)
    (one : f = g * m₁) (two : f = g * m₂) : g = 0 := by
  have h : g * (m₁ - m₂) = 0 := by nlinarith [one,two]
  exact (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr m)

assert_no_sorry staggered_power
assert_no_sorry word_probability
assert_no_sorry flux_reversal_test
end OPH.ReciprocalSeam.MassCurrent
