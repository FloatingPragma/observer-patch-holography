import Mathlib

namespace OPH.MamenasVisser.GatewayCyclicClock

/-- On the protected code the joint filter reads the order and leaves no local
    membership record. Both native signs have the same two scalar magnitudes. -/
theorem filtered_exchange {V : Type*} [AddCommGroup V] [Module ℂ V]
    (filter : V →ₗ[ℂ] V) (original exchanged : V) (s : ℂ)
    (oldOrder : filter original = 0) (newOrder : filter exchanged = exchanged) :
    let emitted := (1/2 : ℂ) • (original + s • exchanged)
    filter emitted = ((1/2 : ℂ)*s) • exchanged ∧
      emitted - filter emitted = (1/2 : ℂ) • original := by
  dsimp only
  constructor
  · simp [oldOrder, newOrder, smul_smul]
  · simp [oldOrder, newOrder, smul_add, smul_smul]

/-- After a retry or exchange, every observed sign has the same branch weight
    on the protected code, and stopping after n stays removes exactly 2^(-n). -/
theorem extra_attempt (n : ℕ) :
    (1 - (1/2 : ℝ)^(n+1)) = (1 - (1/2 : ℝ)^n) + (1/2)*(1/2 : ℝ)^n := by
  rw [pow_succ]
  ring

/-- The observed two-period fringe follows from the measured one-period trace. -/
theorem clock_two (g q e : ℝ) (trace : Real.cos e = Real.cos g * Real.cos q) :
    Real.cos (2*e) = 2*(Real.cos g * Real.cos q)^2-1 := by
  rw [Real.cos_two_mul, trace]

end OPH.MamenasVisser.GatewayCyclicClock
