import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A local charge detector on a repeated finite release. The spectral decomposition,
    calibration and norm bound of the detector are explicit physical inputs. -/
namespace ReciprocalSeamV5.LocalMemory
open Finset

/-- In a fixed reference mode the squared column norm is the second moment
    of the ensemble eigenvalues. Removing its diagonal leaves the variance.
    A bound on those eigenvalues thus bounds the measured score. -/
theorem memoryCap {n : ℕ} (p a : Fin n → ℝ) {cap w score : ℝ}
    (hp : ∀ i, 0 ≤ p i) (ha : ∀ i, 0 ≤ a i) (hcap : ∀ i, a i ≤ cap)
    (hpos : 0 ≤ cap) (hw : ∑ i, p i * a i = w)
    (h : score ^ 2 = 4 * ((∑ i, p i * (a i) ^ 2) - w ^ 2)) :
    score ≤ cap := by
  have hsecond : ∑ i, p i * (a i) ^ 2 ≤ cap * w := by
    rw [← hw, mul_sum]
    apply sum_le_sum
    intro i _
    have hmul := mul_le_mul_of_nonneg_right (hcap i) (mul_nonneg (hp i) (ha i))
    nlinarith only [hmul]
  nlinarith only [hpos, h, hsecond, sq_nonneg (cap - 2*w)]

/-- Every interval-certified launch weight yields the same lower bound
    independently of the unobserved start phase. -/
theorem freeMemory {w score : ℝ} (h : score^2 = 4*w*(1-w))
    (hscore : 0 ≤ score) (hl : 0.2096 < w) (hu : w < 0.556) :
    0.814 < score := by
  have : 0 < (w - 0.2096) * (0.7904 - w) :=
    mul_pos (by linarith) (by linarith)
  nlinarith only [h, hscore, this]

/-- Absolute score changes at most twice the change of the column.
    A real rate error d per stop gives at most 5 d in Euclidean norm. -/
theorem copyContrast {free other d : ℝ}
    (hf : 0.814 < free) (hc : other ≤ 0.501)
    (h : free - other ≤ 2*2.503*5*d) : 0.0125 < d := by
  linarith

/-- Subtracting the midrange constant removes the factor two, because
    the calibrated filter annihilates constants. -/
theorem change {free span : ℝ} (hf : 0.814 < free)
    (h : free ≤ 2.503*5*span) : 0.065 < span := by
  linarith

assert_no_sorry memoryCap
assert_no_sorry freeMemory
assert_no_sorry copyContrast
assert_no_sorry change
end ReciprocalSeamV5.LocalMemory
