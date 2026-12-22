import Mathlib.Tactic

namespace OPH.MamenasVisser.LiveBooking

/-- A terminal responding only to its final local binary booking. -/
def terminal (weight r₀ r₁ : ℝ) : ℝ := (1-weight)*r₀ + weight*r₁

/-- A finite source-reversal response factors into a changed booking
probability and the independently clamped material response. -/
theorem signed_response (u v r₀ r₁ : ℝ) :
    terminal v r₀ r₁ - terminal u r₀ r₁ = (v-u)*(r₁-r₀) := by
  unfold terminal
  ring

section History

variable {S O : Type*}

/-- Probability of one complete sequence of public bookings for a given
conditional stock-preparation program. -/
def weight (book : S → O → ℝ) (service : S → O → S) (s : S) : List O → ℝ
  | [] => 1
  | o :: tail => book s o * weight book service (service s o) tail

/-- Two sources with identical one-port marginals throughout every common
record have equal booking probabilities for every finite adaptive history.
The independent-stock SWAP read and the identical local conditional
channels discharge the two inductive hypotheses for the colour source. -/
theorem indistinguishable_histories (book : S → O → ℝ) (service : S → O → S)
    (related : S → S → Prop)
    (sameRead : ∀ a b, related a b → ∀ o, book a o = book b o)
    (sameEffect : ∀ a b, related a b → ∀ o, related (service a o) (service b o))
    (w : List O) (a b : S) (h : related a b) :
    weight book service a w = weight book service b w := by
  induction w generalizing a b with
  | nil => rfl
  | cons o tail ih =>
    simp only [weight]
    rw [sameRead a b h o, ih (service a o) (service b o) (sameEffect a b h o)]

end History

end OPH.MamenasVisser.LiveBooking

