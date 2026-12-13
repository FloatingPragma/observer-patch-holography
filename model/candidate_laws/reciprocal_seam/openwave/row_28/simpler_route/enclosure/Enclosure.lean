import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One calibrated spherical cut and an independent upper bound on the
records needed for its enclosing horizon. All areas here are scaled by
the same positive factor. The geometry, encoding and counting estimates
are separate hypotheses. -/

namespace ReciprocalSeam.Enclosure
open Finset

/-- An admitted fraction of a screen and the largest admissible horizon
budget bound the squared lapse on their common static branch. -/
theorem limit_of_coverage {cut horizon budget lower q : ℝ}
    (positive : 0 < horizon) (contained : cut = horizon * (1-q^2))
    (covered : lower ≤ cut) (cap : horizon ≤ budget) :
    lower ≤ horizon ∧ horizon * q^2 ≤ budget - lower := by
  have h := mul_nonneg positive.le (sq_nonneg q)
  constructor <;> nlinarith only [contained, covered, cap, h]

/-- No independent lower code bound is needed if the *entire* screen is
calibrated inside the static closure and the opposite inequality holds. -/
theorem exact_enclosure {cut horizon screen q : ℝ}
    (positive : 0 < horizon) (contained : cut = horizon * (1-q^2))
    (covered : screen ≤ cut) (cap : horizon ≤ screen) :
    horizon = screen ∧ q = 0 := by
  obtain ⟨lower, deficit⟩ := limit_of_coverage positive contained covered cap
  refine ⟨le_antisymm cap lower, ?_⟩
  by_contra h
  have hq : 0 < q^2 := sq_pos_of_ne_zero h
  linarith [mul_pos positive hq]

/-- The gap also allows a multiplicative error on both sides. -/
theorem uncertainty {cut horizon screen q a b : ℝ}
    (positive : 0 < horizon) (contained : cut = horizon * (1-q^2))
    (covered : (1-a)*screen ≤ cut) (cap : horizon ≤ (1+b)*screen) :
    (1-a)*screen ≤ horizon ∧ horizon*q^2 ≤ (a+b)*screen := by
  obtain ⟨lower, deficit⟩ := limit_of_coverage positive contained covered cap
  exact ⟨lower, by linarith⟩

/-- At zero lapse *finite* optical area in central light units cannot
represent a positive proper area by the static shell conversion. -/
theorem zero_optical {cut q optical : ℝ} (fixed : q = 0)
    (area : cut = q^2 * optical) : cut = 0 := by
  rw [area, fixed, zero_pow (by decide : 2 ≠ 0), zero_mul]

/-- A previously recorded outcome independent of the later word can
index the decoder and the reference for each conditional experiment.
Averaging the conditional moment bound costs no extra factor. -/
theorem shared_record {ι : Type*} [Fintype ι]
    (p moment : ι → ℝ) (nonneg : ∀ i, 0 ≤ p i)
    (mass : ∑ i, p i = 1) {bound : ℝ}
    (each : ∀ i, moment i ≤ bound) :
    ∑ i, p i * moment i ≤ bound := by
  calc
    _ ≤ ∑ i, p i * bound :=
      sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (each i) (nonneg i)
    _ = bound := by rw [← sum_mul, mass, one_mul]

/-- Both exact exposure counts and two fresh reads of the same trial.
Logarithm bounds are checked separately on rational endpoints. -/
theorem two_copy {grants formed overhead rate : ℝ}
    (grant : grants ≤ 1/4) (birth : formed ≤ 0.051421)
    (finite : overhead ≤ 0.0000001)
    (read : rate ≤ grants*1.4624592 + formed*0.6330228 + overhead) :
    rate < 0.398166 := by linarith

/-- Even an instrument with an additional selectable sign per birth
would require a low lapse to enclose the full specified area. -/
theorem sign_control {horizon cut q : ℝ}
    (contained : cut = horizon * (1-q^2))
    (covered : 0.40774206035 ≤ cut)
    (positive : 0 < horizon) (cap : horizon ≤ 0.433808) :
    q < 0.24513 := by
  by_contra! h
  have sq : 0.24513^2 ≤ q^2 := by nlinarith
  have upper := mul_le_mul_of_nonneg_left sq positive.le
  linarith only [upper, contained, covered, cap]

assert_no_sorry limit_of_coverage
assert_no_sorry exact_enclosure
assert_no_sorry uncertainty
assert_no_sorry zero_optical
assert_no_sorry shared_record
assert_no_sorry two_copy
assert_no_sorry sign_control

end ReciprocalSeam.Enclosure
