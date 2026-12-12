import Mathlib.Data.Fintype.Card
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Work and spectral moments from three unwrapped phases, assuming
the displaced vacuum comparison at h = 1/3. -/
namespace ReciprocalSeam.CatalogueSource.Fringe
set_option autoImplicit false
variable {ι : Type*} [Fintype ι]

theorem phases (e l : ι → ℝ) (s p q r : ℝ)
    (one : p = -(s + ∑ i, e i)/3)
    (two : q = -(2*s + ∑ i, (2 - l i / 9) * e i)/3)
    (three : r = -(3*s + ∑ i, ((2 - l i / 9)^2 - 1) * e i)/3) :
    -3*p = s + ∑ i, e i ∧
    27*(q - 2*p) = ∑ i, l i * e i ∧
    27*(r - 2*q + p) = ∑ i, (2*l i - l i^2/9) * e i := by
  rw [one, two, three]
  have h : ∀ x y : ℝ, (2 - x / 9) * y = 2*y - (x*y)*(1/9) := by
    intros; ring
  constructor
  · ring
  constructor
  · simp_rw [h, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
    ring
  · have z : ∀ x y : ℝ, ((2 - x / 9)^2 - 1) * y =
        2*((2 - x/9)*y) - y - ((2*x - x^2/9)*y)*(1/9) := by
      intros; ring
    simp_rw [z, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
    ring

assert_no_sorry phases
end ReciprocalSeam.CatalogueSource.Fringe
