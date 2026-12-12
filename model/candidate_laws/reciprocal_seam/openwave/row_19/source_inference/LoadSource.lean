import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Load comparisons on the two-guard apertures. The history prices come from
the finite enumeration. A timelike interpretation requires separate proper
surveys, ordinary stress calibrations and equilibrium on every claimed frame.
-/

set_option autoImplicit false

namespace GuardLoad

open Finset

variable {I : Type*} [Fintype I]

/-- A and B are centred guard loads. A+B is the six-owner load minus six.
D is the information in bits relative to the most probable history. -/
theorem load_slope (A B D d : I → ℝ) (k : ℝ)
    (price : ∀ i, 2 * D i = (A i - B i)^2 + k * (A i)^2 + (B i)^2)
    (ha : ∑ i, d i * (A i)^2 = 0) (hb : ∑ i, d i * (B i)^2 = 0) :
    2 * (∑ i, d i * D i) = -(∑ i, d i * (A i + B i)^2) := by
  have eq (i : I) :
      2 * (d i * D i) + d i * (A i + B i)^2 =
        (k + 2) * (d i * (A i)^2) + 3 * (d i * (B i)^2) := by
    linear_combination d i * price i
  have h := congrArg (fun f : I → ℝ => ∑ i, f i) (funext eq)
  simp only [sum_add_distrib, ← mul_sum, ha, hb] at h
  linarith

/-- On this support the centred guards have no opposite extremes.
U is their joint extreme flag. The input on the summed variance is
load_slope. The ordinary expectation of U is 1/66. -/
theorem one_cap (A B U p q : I → ℝ) (j : ℝ)
    (support : ∀ i, (A i + B i)^2 = (A i)^2 + (B i)^2 + 2 * U i)
    (nonneg : ∀ i, 0 ≤ q i * U i)
    (ordinary : ∑ i, p i * U i = 1/66)
    (ha : ∑ i, (q i - p i) * (A i)^2 = 0)
    (hb : ∑ i, (q i - p i) * (B i)^2 = 0)
    (slope : 2*j = -(∑ i, (q i - p i) * (A i + B i)^2)) :
    j = 1/66 - (∑ i, q i * U i) ∧ j ≤ 1/66 := by
  have eq (i : I) : (q i - p i) * (A i + B i)^2 =
      (q i - p i) * (A i)^2 + (q i - p i) * (B i)^2 +
      2 * (q i * U i - p i * U i) := by
    rw [support]
    ring
  simp_rw [eq, sum_add_distrib, ← mul_sum, sum_sub_distrib, ha, hb, ordinary] at slope
  have hu : 0 ≤ ∑ i, q i * U i := sum_nonneg (fun i _ => nonneg i)
  constructor <;> linarith

/-- At fixed summed variance the sum of the regional slopes in bits
is the change in the covariance of the centred regional totals X,Y. -/
theorem paired (X Y d : I → ℝ) (j k : ℝ)
    (hx : 2*j = -(∑ i, d i * (X i)^2))
    (hy : 2*k = -(∑ i, d i * (Y i)^2))
    (fixed : ∑ i, d i * (X i + Y i)^2 = 0) :
    j+k = ∑ i, d i * (X i * Y i) := by
  have eq (i : I) : d i * (X i + Y i)^2 =
      d i * (X i)^2 + d i * (Y i)^2 + 2 * (d i * (X i * Y i)) := by ring
  simp_rw [eq, sum_add_distrib, ← mul_sum] at fixed
  linarith

/-- Four words have both pairs unlike, and two have both pairs equal.
A fair vote has mean zero inside this six-word group. -/
theorem six_bound (a b c d e f : ℝ) (fair : a+b+c+d+e+f = 0)
    (he : |e| ≤ 1) (hf : |f| ≤ 1) : |a+b+c+d| ≤ 2 := by
  rcases abs_le.mp he with ⟨e₁,e₂⟩
  rcases abs_le.mp hf with ⟨f₁,f₂⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- A majority, with fair division of ties, is optimal given the retained
votes when the conditional excess price is proportional to the vote sum. -/
theorem vote_bound (p u s : I → ℝ) (hp : ∀ i, 0 ≤ p i) (hu : ∀ i, |u i| ≤ 1) :
    (∑ i, p i * (u i * s i)) ≤ ∑ i, p i * |s i| := by
  apply sum_le_sum
  intro i _
  apply mul_le_mul_of_nonneg_left _ (hp i)
  calc
    u i * s i ≤ |u i * s i| := le_abs_self _
    _ = |u i| * |s i| := abs_mul _ _
    _ ≤ 1 * |s i| := mul_le_mul_of_nonneg_right (hu i) (abs_nonneg _)
    _ = |s i| := one_mul _

/-- The dimensionless scalar is the five-frame trace decoder times
h = η Cℓ. E includes all errors in nats. F is the ordinary-subtracted
Einstein contraction. V is the slope of the variance, in load units.
L is the conversion ln 2. -/
theorem static_reading (F V : Fin 5 → ℝ) (h R L E : ℝ)
    (decoder : R = (F 1 + F 2 + F 3 + F 4)/8 - 3*F 0/2)
    (read : ∀ i, |h*F i + L * V i/2| ≤ E) :
    |h*R - L*(12*V 0 - V 1 - V 2 - V 3 - V 4)/16| ≤ 2*E := by
  have eq := congrArg (fun r : ℝ => h*r) decoder
  change h*R = h*_ at eq
  rcases abs_le.mp (read 0) with ⟨a,b⟩
  rcases abs_le.mp (read 1) with ⟨c,d⟩
  rcases abs_le.mp (read 2) with ⟨e,f⟩
  rcases abs_le.mp (read 3) with ⟨g,i⟩
  rcases abs_le.mp (read 4) with ⟨j,k⟩
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Four copies of the same bounded instrument cannot supply an
attractive response if the rest slope saturates its upper endpoint.
The physical frame identification is a hypothesis. -/
theorem same_cap (F : Fin 5 → ℝ) (h R J E : ℝ)
    (decoder : R = (F 1 + F 2 + F 3 + F 4)/8 - 3*F 0/2)
    (rest : J-E ≤ h*F 0) (boost : ∀ i, i ≠ 0 → h*F i ≤ J+E) :
    h*R ≤ -J + 2*E := by
  rw [decoder]
  linarith [boost 1 (by decide), boost 2 (by decide), boost 3 (by decide),
            boost 4 (by decide)]

end GuardLoad

assert_no_sorry GuardLoad.load_slope
assert_no_sorry GuardLoad.one_cap
assert_no_sorry GuardLoad.paired
assert_no_sorry GuardLoad.six_bound
assert_no_sorry GuardLoad.vote_bound
assert_no_sorry GuardLoad.static_reading
assert_no_sorry GuardLoad.same_cap
#print axioms GuardLoad.load_slope
#print axioms GuardLoad.one_cap
#print axioms GuardLoad.paired
#print axioms GuardLoad.six_bound
#print axioms GuardLoad.vote_bound
#print axioms GuardLoad.static_reading
#print axioms GuardLoad.same_cap
