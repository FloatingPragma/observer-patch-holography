import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.RetainedScalar

open scoped ComplexConjugate

/-- The bare exchange moves the address and leaves the shared link fixed.
    The one-mark compensation constraint therefore rejects the moved term. -/
theorem bare_exchange_refused (address link : Bool) (h : address = link) :
    (!address) ≠ link := by
  subst link
  cases address <;> decide

/-- On a retained dressed sign branch, the same terminal tag and scalar flag
    at either charge address have equal weight. The complex setting includes
    both signs and any independently chosen phase of the comparison. -/
theorem retained_address_balance (left right phase : ℂ) (h : phase.normSq = 1) :
    ((phase * left + right) / 2).normSq =
      ((left + conj phase * right) / 2).normSq := by
  have hu : phase * conj phase = 1 := by
    rw [Complex.mul_conj, h]
    norm_num
  have hv : (phase * left + right) / 2 =
      phase * ((left + conj phase * right) / 2) := by
    linear_combination -(right / 2) * hu
  rw [hv, Complex.normSq_mul, h, one_mul]

/-- An outcome with the retained balance cannot select a nonzero
    one-direction charge step as its complete output. -/
theorem balanced_step_vanishes (left right : ℂ)
    (h : left.normSq = right.normSq) (hstep : left = 0 ∨ right = 0) :
    left = 0 ∧ right = 0 := by
  rcases hstep with hleft | hright
  · exact ⟨hleft, Complex.normSq_eq_zero.mp (by simpa [hleft] using h.symm)⟩
  · exact ⟨Complex.normSq_eq_zero.mp (by simpa [hright] using h), hright⟩

end OPH.MamenasVisser.RetainedScalar
