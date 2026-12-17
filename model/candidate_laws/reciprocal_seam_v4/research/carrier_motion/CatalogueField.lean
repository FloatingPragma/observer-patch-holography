import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed readings in a scalar or Maxwell reconstruction.
The weights and the availability of the tests are hypotheses. -/
namespace ReciprocalSeamV4.CatalogueField

/-- The difference between successive samples of the accumulated
response is the single impulse reading at that delay. -/
theorem response (p g : ℕ → ℝ) (d h : ℝ)
    (step : ∀ n, p (n+1)-p n = -(h*d)*g (n+1)) (m : ℕ) :
    p m - p 0 = -(h*d) * ∑ j ∈ Finset.range m, g (j+1) := by
  induction m with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, mul_add, ← ih, ← step n]
    ring

theorem lostSign (x v : ℝ) :
    ((-x)^2-v, (-x)^4-6*v*(-x)^2+3*v^2) =
    (x^2-v, x^4-6*v*x^2+3*v^2) := by
  apply Prod.ext <;> simp
  ring

theorem reference (x r v : ℝ) :
    ((x+r)^2-v)-((x-r)^2-v) = 4*r*x := by ring

/-- Bound the response in one fixed real bulk test by the angular
weight on which its input readings change and the squared changes. -/
theorem support {ι : Type*} (s : Finset ι) (a f : ι → ℝ)
    (R Ω E : ℝ) (read : R=∑ i ∈ s, a i*f i)
    (weight : Ω=∑ i ∈ s, (a i)^2) (cost : E=∑ i ∈ s, (f i)^2) :
    R^2 ≤ Ω*E := by
  rw [read,weight,cost]
  exact Finset.sum_mul_sq_le_sq_mul_sq _ _ _

/-- Coherent alignment gives equality at every resolution. -/
theorem aligned {ι : Type*} (s : Finset ι) (a : ι → ℝ) (c : ℝ)
    (unit : ∑ i ∈ s, (a i)^2=1) :
    ∑ i ∈ s, a i*(a i*c) = c := by
  simp_rw [← mul_assoc, ← pow_two]
  rw [← Finset.sum_mul, unit, one_mul]

assert_no_sorry response
assert_no_sorry lostSign
assert_no_sorry reference
assert_no_sorry support
assert_no_sorry aligned
end ReciprocalSeamV4.CatalogueField
