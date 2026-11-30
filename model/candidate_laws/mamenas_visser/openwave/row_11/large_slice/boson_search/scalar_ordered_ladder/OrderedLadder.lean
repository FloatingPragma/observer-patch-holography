import Mathlib.Analysis.Complex.Norm
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.OrderedLadder

open scoped ComplexConjugate

/-- An address-odd phase aligns both order amplitudes when the scalar
    records differ by a unit phase. This holds for each terminal outcome. -/
theorem odd_phase_aligns (left right phase : ℂ) (h : phase.normSq = 1)
    (hrecord : right = phase * left) :
    (left - conj phase * right) / 2 = 0 ∧ (right - phase * left) / 2 = 0 := by
  have hu : conj phase * phase = 1 := by
    simpa [mul_comm, h] using Complex.mul_conj phase
  rw [hrecord, ← mul_assoc, hu, one_mul, sub_self, zero_div]
  simp

/-- A single address-independent correction can align both orders only
    for relative phases of order at most two on any nonzero component. -/
theorem common_phase_requires_involution
    (left phase correction : ℂ) (hl : left ≠ 0)
    (hforward : left = correction * (phase * left))
    (hreverse : phase * left = correction * left) : phase ^ 2 = 1 := by
  have hc : phase = correction := mul_right_cancel₀ hl hreverse
  rw [← hc, ← mul_assoc, ← pow_two] at hforward
  have heq : (1 : ℂ) * left = phase ^ 2 * left := by simpa using hforward
  exact (mul_right_cancel₀ hl heq).symm

/-- Even the best phase correction cannot remove a mismatch in the
    magnitude of the independently read scalar overlap. -/
theorem magnitude_bounds_wrong_order (overlap analyzer : ℂ) (h : ‖analyzer‖ = 1) :
    (1 - ‖overlap‖) / 2 ≤ (1 - (analyzer * overlap).re) / 2 := by
  have hb := Complex.re_le_norm (analyzer * overlap)
  rw [Complex.norm_mul, h, one_mul] at hb
  linarith only [hb]

end OPH.MamenasVisser.OrderedLadder
