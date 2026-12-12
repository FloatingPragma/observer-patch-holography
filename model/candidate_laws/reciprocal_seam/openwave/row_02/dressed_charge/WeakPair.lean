import Lean

/-!
Two matched chambers. The field meter runs for all four settings.
Opening a chamber adds the measured odd exchange excess for its side.
-/
namespace ReciprocalSeam.WeakPair

variable {R : Type} [Lean.Grind.CommRing R]

def price (p q field x y : R) : R := field + x*p + y*q

/-- Two one-sided waits and an idle wait predict the full comparison. -/
theorem both (p q f : R) :
    price p q f 1 1 = price p q f 1 0 + price p q f 0 1 - price p q f 0 0 := by
  unfold price
  grind

/-- The three comparisons fix both switching prices and the common term. -/
theorem switch (p q f a b c : R)
    (h₀ : price p q f 0 0 = price a b c 0 0)
    (h₁ : price p q f 1 0 = price a b c 1 0)
    (h₂ : price p q f 0 1 = price a b c 0 1) :
    p = a ∧ q = b ∧ f = c := by
  unfold price at *
  grind

/-- The full observed pair includes loads eleven and thirteen in the
issued chambers, against two twelves. Both terms use the same exposure. -/
def excess (minus plus blank μ : R) : R :=
  (minus + 13*μ) + (plus + 11*μ) - 2*(blank + 12*μ)

/-- Equal conjugate meter readings yield a shift-independent half-gap. -/
theorem paired (m b μ : R) : excess m m b μ = 2*(m-b) := by
  unfold excess
  grind

/-- Even arbitrary independent switch settings leave opposite parked
costs unrestricted. They enter only as a sum. -/
theorem ambiguity (p q f a b a' b' : R) :
    (∀ x y, price p q (f+a+b) x y = price p q (f+a'+b') x y) ↔
    ∃ c : R, a' = a+c ∧ b' = b-c := by
  unfold price
  constructor
  · intro h
    have := h 0 0
    exact ⟨a'-a, by grind⟩
  · rintro ⟨c, h, k⟩ x y
    grind

end ReciprocalSeam.WeakPair
