import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Arithmetic of the overlap argument. The spectral integrals, the restriction
   to separated arms and the bounds on roundoff are established separately. -/
namespace ReciprocalSeam.SwitchWork

/-- Account for every subsequent junction interaction. -/
theorem persistence (overlap accumulated : ℕ → ℝ)
    (start : 264/1000 < overlap 0)
    (zero : accumulated 0 = 0)
    (budget : ∀ n, accumulated n ≤ 12/1000)
    (step : ∀ n, overlap n - overlap (n+1) ≤ accumulated (n+1) - accumulated n)
    (n : ℕ) : 252/1000 < overlap n := by
  have aux : ∀ k, 264/1000 < overlap k + accumulated k := by
    intro k
    induction k with
    | zero => linarith
    | succ k ih => linarith [step k]
  linarith [aux n, budget n]

/-- Transfer from the ideal comparison to a finite tree. -/
theorem escape (overlap outside timing large : ℝ)
    (lower : 252/1000 < overlap)
    (small : outside ≤ 1/1000) (detuning : timing ≤ 1/1000)
    (compare : overlap ≤ outside + timing + large) :
    1/16 < large^2 := by
  have h : 1/4 < large := by linarith
  nlinarith

/-- The signed work sum is measured at the same layer of successive sweeps.
    A linear increase in the terminal mean cannot have a uniform ceiling. -/
theorem work (n prob diameter electric active start total : ℝ)
    (length : 0 ≤ n)
    (event : 1/16 < prob)
    (span : 2 * n / 3 * prob ≤ diameter)
    (gauss : diameter ≤ 108 * electric)
    (positive : 0 ≤ active)
    (identity : total = 6 * (electric + active - start)) :
    n / 432 - 6*start ≤ total := by
  nlinarith [mul_le_mul_of_nonneg_left event.le length]

end ReciprocalSeam.SwitchWork
