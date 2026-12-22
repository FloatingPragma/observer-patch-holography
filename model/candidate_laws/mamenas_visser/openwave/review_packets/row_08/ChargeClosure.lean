import Mathlib.Tactic

namespace OPH.MamenasVisser.ConjugateCharge

/-- Equal sector probabilities give equal readings of every conserved local
    meter in the measured two-projector commutant. -/
theorem equal_conserved_charge (q₀ q₁ p₀ p₁ r₀ r₁ : ℝ)
    (h₀ : p₀ = r₀) (h₁ : p₁ = r₁) :
    q₀*p₀+q₁*p₁ = q₀*r₀+q₁*r₁ := by rw [h₀, h₁]

theorem equal_and_opposite_is_zero {a b : ℝ} (same : a=b) (opposite : a = -b) :
    a=0 ∧ b=0 := by constructor <;> linarith

/-- Every retained comparison sign preserves an inventory which commutes
    with the exchange, independent of the sign's normalization. -/
theorem retained_branch_preserves {R : Type*} [Ring R] (n swap : R)
    (h : n*swap=swap*n) (sign : R) (hs : n*sign=sign*n) :
    n*(1+sign*swap)=(1+sign*swap)*n := by
  calc
    n*(1+sign*swap) = n+(n*sign)*swap := by noncomm_ring
    _ = n+(sign*n)*swap := by rw [hs]
    _ = n+sign*(swap*n) := by rw [mul_assoc, h]
    _ = (1+sign*swap)*n := by noncomm_ring

end OPH.MamenasVisser.ConjugateCharge
