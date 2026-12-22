import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Work on a Relay contact

Use the Loom kinetic normalization and the sign of the lower home's gain f.
The central field before and after the kick is e and e'. The symbols b and
b' include the step factor on the central loop gradient. The calibrated
action, meter statistics and identification of a material store are inputs.
-/

namespace UnisonRelay.Exchange

noncomputable def midpoint (e e' f : ℝ) := f * (e + e') / 12

/-- The source term of the staggered edge balance, with the edge-to-loop
flux left explicit. A full conserved energy also needs the ring balance. -/
theorem edge {e e' f b : ℝ} (b' : ℝ) (step : e' = e + f - b) :
    (e'^2 - e' * b') / 12 - (e^2 - e * b) / 12 =
      midpoint e e' f - e' * (b + b') / 12 := by
  rw [step]
  unfold midpoint
  ring

/-- The kinetic change when the transfer is applied before the loop kick.
At zero opening it is 1/12 for either unit orientation. The midpoint term
differs by the mixed loop contribution. -/
theorem source_first {e e' f b : ℝ} (step : e' = e + f - b) :
    ((e + f)^2 - e^2) / 12 = midpoint e e' f + f * b / 12 := by
  rw [step]
  unfold midpoint
  ring

/-- m and c are errors in the opening midpoint and closing meter.
z is the error in the loop correction to the current reading. -/
theorem meter_errors {e e' f b : ℝ} (m c z : ℝ) (step : e' = e + f - b) :
    midpoint (e + m) (e' + c) f - midpoint e e' f = f / 12 * (m + c) ∧
    (e' + c) - (e + m) + (b + z) - f = c - m + z := by
  rw [step]
  unfold midpoint
  constructor <;> ring

open scoped InnerProductSpace
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- For centred errors in conditional real L² the inner products are
covariances. Hold the gain fixed. Equal marginal variances and zero
covariance with the loop noise suffice. Independence additionally uses
joint Gaussianity. Later decisions may depend on this closing meter. -/
theorem zero_covariance (f : ℝ) (m c z : V)
    (same : ⟪m, m⟫_ℝ = ⟪c, c⟫_ℝ) (hm : ⟪m, z⟫_ℝ = 0) (hc : ⟪c, z⟫_ℝ = 0) :
    ⟪(f / 12) • (m + c), c - m + z⟫_ℝ = 0 := by
  simp only [real_inner_smul_left, inner_add_left, inner_add_right, inner_sub_right]
  rw [same, hm, hc, real_inner_comm c m]
  ring

theorem work_variance (f : ℝ) (m c : V)
    (hm : ⟪m, m⟫_ℝ = 3) (hc : ⟪c, c⟫_ℝ = 3) (hmc : ⟪m, c⟫_ℝ = 0) :
    ⟪(f / 12) • (m + c), (f / 12) • (m + c)⟫_ℝ = f^2 / 24 := by
  simp only [real_inner_smul_left, real_inner_smul_right, inner_add_left, inner_add_right]
  rw [hm, hc, real_inner_comm m c, hmc]
  ring

/-- Assume the labels x and y (e.g. clock spectra measured in transported
frames) follow the hands unchanged across this exchange. Even a joint
function of the load and the label gives zero net payment when summed
over the two homes with one common rule. No claim about fixed-frame
populations, apparatus, later reset, or an interaction energy is implied. -/
theorem swap_debit {S : Type*} (stock : ℕ → S → ℝ) (a b : ℕ) (x y : S) :
    (stock a x + stock b y) - (stock b y + stock a x) = 0 := by ring

/-- A 01 → 10 or 10 → 01 contact has f² = 1. At e = 0 that additive
stock misses the transfer-first work by exactly 1/12 in either direction.
For midpoint work at the same opening also require a zero loop kick. -/
theorem unpaid {S : Type*} (stock : ℕ → S → ℝ) (a b : ℕ) (x y : S)
    (f : ℝ) (unit : f^2 = 1) :
    ((0 + f)^2 - (0 : ℝ)^2) / 12 -
      ((stock a x + stock b y) - (stock b y + stock a x)) = 1 / 12 := by
  rw [swap_debit, zero_add, unit]
  ring

/-- In one stationary energy convention a release from rest with no
internal debit must import at least the positive total field work.
The balance must include all other signed exchanges in supplied. -/
theorem rest_release {W supplied kinetic internalBefore internalAfter : ℝ}
    (positive : 0 < W) (motion : 0 ≤ kinetic)
    (noDebit : internalBefore ≤ internalAfter)
    (balance : supplied + internalBefore = W + kinetic + internalAfter) :
    W ≤ supplied ∧ 0 < supplied := by
  constructor <;> linarith

assert_no_sorry edge
assert_no_sorry source_first
assert_no_sorry meter_errors
assert_no_sorry zero_covariance
assert_no_sorry work_variance
assert_no_sorry swap_debit
assert_no_sorry unpaid
assert_no_sorry rest_release

end UnisonRelay.Exchange
