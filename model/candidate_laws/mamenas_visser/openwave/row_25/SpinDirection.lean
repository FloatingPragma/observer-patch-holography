import Mathlib

namespace OPH.MamenasVisser.SpinDirection

/-- A linearly polarized receiver w has zero expectation of i times
the real cross-product matrix for any chosen axial direction (a,b,c). -/
theorem skew_line_diagonal (a b c x y z : ℝ) :
    x * (-c*y + b*z) + y * (c*x - a*z) + z * (-b*x + a*y) = 0 := by ring

/-- On a twice-pure contact the AB sign is the only random booking.
Conjugate circular sources with identical real-screen overlap give the
same weight to every firing word, including the all-idle word. -/
theorem word_weight (overlap₁ overlap₂ : ℝ) (same : overlap₁ = overlap₂) (active idle : ℕ) :
    ((1-overlap₁)/2)^active * (1-(1-overlap₁)/2)^idle =
    ((1-overlap₂)/2)^active * (1-(1-overlap₂)/2)^idle := by rw [same]

/-- When a word has equal weight under spin reversal, and the receiver's
conditional response is fixed, marginalizing all words cannot transmit its sign. -/
theorem spin_blind_receiver {W : Type*} [Fintype W] (p q click : W → ℝ)
    (sameWord : ∀ w, p w = q w) : ∑ w, p w * click w = ∑ w, q w * click w := by
  simp_rw [sameWord]

/-- Opposite directions can have unrelated reception; the spin difference
within each mirrored setup removes this bias from the paired comparison. -/
theorem double_difference (forward backward : ℝ) :
    ((forward - backward) - (forward - backward)) / 2 = 0 := by ring

/-- Reversing the supplied receiver polarization interchanges the two
source-sign rates in each arm of a given mirror pair. -/
theorem screen_polarity_flip (fp fm bp bm : ℝ) :
    ((fm-bm)-(fp-bp))/2 = -(((fp-bp)-(fm-bm))/2) := by ring

end OPH.MamenasVisser.SpinDirection

