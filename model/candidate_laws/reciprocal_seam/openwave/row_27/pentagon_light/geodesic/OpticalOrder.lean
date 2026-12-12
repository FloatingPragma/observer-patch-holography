import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Equal endpoint radii. Compress each angular increment of a candidate
ray by the same positive factor, keeping its radial history. -/
namespace OPH.OpticalOrder
set_option autoImplicit false

/-- Squared Euclidean length from counts in two directions 60 degrees apart. -/
theorem length (m a : ℝ) :
    a^2 + a*(m-a) + (m-a)^2 = m^2-a*(m-a) := by ring

/-- A radial optical ruler gives the same radial term R and angular
coefficient B to the original and compressed paths. B already includes
the original squared angular increment. -/
theorem compress {n : ℕ} {c : ℝ} (hc : 0 < c) (hc' : c ≤ 1)
    (R B L S : Fin n → ℝ) (hb : ∀ i, 0 ≤ B i) (hl : ∀ i, 0 ≤ L i)
    (long : ∀ i, L i ^ 2 = R i + B i)
    (short : ∀ i, S i ^ 2 = R i + c^2*B i)
    (earliest : ℝ) (feasible : earliest ≤ ∑ i, S i) :
    earliest ≤ ∑ i, L i := by
  apply feasible.trans
  apply Finset.sum_le_sum
  intro i _
  have h : 0 ≤ 1-c^2 := by nlinarith
  nlinarith only [short i, long i, mul_nonneg h (hb i), hl i]

/-- The smaller angular span cannot arrive strictly later on one
ordered receiver clock if the compressed path is an admissible comparison. -/
theorem impossible {tSmall tLarge : ℝ} (clock : ℝ → ℝ)
    (ordered : ∀ x y, x ≤ y → clock x ≤ clock y)
    (compression : tSmall ≤ tLarge)
    (observed : clock tLarge < clock tSmall) : False :=
  (not_lt_of_ge (ordered _ _ compression)) observed

/-- The same obstruction survives small timing errors at both fronts. -/
theorem allowance {small large i j e f : ℝ}
    (h : small ≤ large) (a : i - small ≤ e) (b : large - j ≤ f) :
    i - j ≤ e + f := by linarith

assert_no_sorry length
assert_no_sorry compress
assert_no_sorry impossible
assert_no_sorry allowance

end OPH.OpticalOrder
