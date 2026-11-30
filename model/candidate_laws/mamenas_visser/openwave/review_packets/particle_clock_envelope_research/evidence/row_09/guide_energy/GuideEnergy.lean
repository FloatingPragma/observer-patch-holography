import Mathlib

namespace OPH.MamenasVisser.GuideEnergy

/-- Each actual Fourier generator is a linear combination of the period,
    its inverse and identity. Such a generator commutes with the period. -/
theorem unitary_phase_function_commutes {R : Type*} [Ring R] [Algebra ℂ R]
    (period inverse : R) (left : inverse * period = 1)
    (right : period * inverse = 1) (a b c : ℂ) :
    (a • 1 + b • period + c • inverse) * period =
      period * (a • 1 + b • period + c • inverse) := by
  simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm,
    one_mul, mul_one, left, right]

/-- A commuting candidate generator is conserved by an actual unitary
    period. This does not identify it with physical energy. -/
theorem commuting_generator_conserved {R : Type*} [Ring R]
    (adjoint period generator : R) (unitary : adjoint * period = 1)
    (commute : generator * period = period * generator) :
    adjoint * generator * period = generator := by
  rw [mul_assoc, commute, ← mul_assoc, unitary, one_mul]

/-- An internal dial can change while the sum of that dial and a
    propagation/mixing term is conserved. -/
theorem internal_change_is_balanced
    {internalBefore internalAfter couplingBefore couplingAfter : ℝ}
    (total : internalBefore + couplingBefore = internalAfter + couplingAfter) :
    internalAfter - internalBefore = couplingBefore - couplingAfter := by linarith

/-- A measured rescaling of a complete admitted code does not change
    which operators commute on that code. -/
theorem scalar_admission_commutes {R : Type*} [Ring R] [Algebra ℂ R]
    (a : ℂ) (period generator : R) (h : generator * period = period * generator) :
    generator * (a • period) = (a • period) * generator := by
  simp only [mul_smul_comm, smul_mul_assoc, h]

end OPH.MamenasVisser.GuideEnergy
