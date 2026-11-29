import Mathlib.Tactic

namespace OPH.MamenasVisser.BookedWork

variable {A : Type*} [Ring A]

/-- Summing both retained parity outcomes preserves a dial commuting with them. -/
theorem unread_comparison (p q h : A)
    (hp : p*p=p) (hq : q*q=q) (hc : p+q=1)
    (cp : p*h=h*p) (cq : q*h=h*q) :
    p*h*p + q*h*q = h := by
  rw [cp, cq, mul_assoc, mul_assoc, hp, hq, ← mul_add, hc, mul_one]

/-- Any conserved additive offset is invisible to a signed turn-work reader. -/
theorem offset_invisible (u v h c : A) (fixed : v*c*u=c) :
    v*(h+c)*u-(h+c)=v*h*u-h := by
  rw [mul_add, add_mul, fixed]
  abel

/-- A Kraus branch of a channel preserving the basis rays and their coherent
pair sums has constant diagonal in the target frame. Its outcome cannot carry
an input-dependent meter record. -/
theorem scalar_diagonal {d : ℕ} (k : Fin d → Fin d → ℂ)
    (basis : ∀ i j, i ≠ j → k i j = 0)
    (pair : ∀ i j, i ≠ j → k i i + k i j = k j i + k j j) (r i : Fin d) :
    k i i = k r r := by
  by_cases h : i = r
  · rw [h]
  · simpa only [basis i r h, basis r i (Ne.symm h), add_zero, zero_add] using pair i r h

end OPH.MamenasVisser.BookedWork
