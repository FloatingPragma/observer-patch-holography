import Mathlib.Tactic
import Mathlib.Data.ZMod.Basic

namespace OPH.JunctionWork

/-- Every completed set of components with no outgoing residue has zero
total boundary. A subset of at most three like terminals therefore contains
all three or none. The incidence cancellation is proved in the text. -/
theorem closed_component {k : ℕ} (hk : k ≤ 3) (zero : (k : ZMod 3) = 0) :
    k = 0 ∨ k = 3 := by
  have divides := (ZMod.natCast_eq_zero_iff k 3).mp zero
  omega

/-- Three times the fundamental Casimir bounds every nontrivial SU(3)
Dynkin pair from below, in the normalization C2(1,0)=4/3. -/
theorem casimir_gap (p q : ℕ) (nontrivial : 1 ≤ p+q) :
    4 ≤ p*p + q*q + p*q + 3*p + 3*q := by
  by_cases hp : p = 0
  · subst p
    simp only [zero_mul, zero_add, mul_zero, add_zero] at *
    have := Nat.mul_le_mul nontrivial nontrivial
    omega
  · have one : 1 ≤ p := by omega
    have := Nat.mul_le_mul one one
    omega

/-- Given certificates for the support lower bound and for a saturating
state, the cost is fixed even for arbitrary probability weights. -/
theorem positive_mixture {ι : Type*} [Fintype ι] (w cost : ι → ℝ) (minimum : ℝ)
    (pos : ∀ i, 0 ≤ w i) (normalized : ∑ i, w i = 1)
    (bounds : ∀ i, minimum ≤ cost i) :
    minimum ≤ ∑ i, w i * cost i := by
  calc
    minimum = (∑ i, w i) * minimum := by rw [normalized, one_mul]
    _ = ∑ i, w i * minimum := Finset.sum_mul ..
    _ ≤ _ := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (bounds i) (pos i)

/-- The loop calibration, in the same energy units, never uses the
measured pair slope. The two errors include sector and loop corrections. -/
theorem calibrated_difference {observed exactCal loop ratio pairErr loopErr : ℝ}
    (pair : |observed - ratio*exactCal| ≤ pairErr)
    (cal : |exactCal-loop| ≤ loopErr) :
    |observed-ratio*loop| ≤ pairErr + |ratio| * loopErr := by
  have eq : observed - ratio*loop =
      observed-ratio*exactCal + ratio*(exactCal-loop) := by ring
  rw [eq]
  calc
    _ ≤ _ := abs_add_le _ _
    _ = _ := by rw [abs_mul]
    _ ≤ _ := add_le_add pair (mul_le_mul_of_nonneg_left cal (abs_nonneg ratio))

end OPH.JunctionWork
