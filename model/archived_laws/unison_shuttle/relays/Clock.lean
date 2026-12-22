import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Static one-write travel inequalities with unknown constant clock
offsets. A cycle composes constraints, which need not record travel by
a single signal. The lengths and the common clock rate are hypotheses.
A lower certificate needs one cycle. An upper certificate uses the
same potential on every directed constraint. -/

namespace Shuttle.Relays.Clock

open Finset

variable {ι : Type*} {n : ℕ} {path : ℕ → ι} {b : ι → ℝ} {d : ℕ → ℝ} {v : ℝ}

/-- The clock offsets telescope even if a home occurs several times. -/
theorem cycle (nonempty : 0 < n) (closed : path n = path 0)
    (step : ∀ t ∈ range n, d t ≤ v * (1 + b (path (t+1)) - b (path t))) :
    (∑ t ∈ range n, d t) / n ≤ v := by
  apply (div_le_iff₀ (Nat.cast_pos.mpr nonempty : (0 : ℝ) < n)).mpr
  calc
    _ ≤ ∑ t ∈ range n, v * (1 + (b (path (t+1)) - b (path t))) := by
      refine sum_le_sum fun t ht => ?_
      simpa only [add_sub_assoc] using step t ht
    _ = v * n := by
      rw [← mul_sum, sum_add_distrib, sum_range_sub (fun t => b (path t)), closed]
      simp

variable {K C unit : ℝ} {p : ι → ℝ} {i j : ι} {length cost : ℝ}

/-- For a proposed speed C/K, the offset at i is p i / C. -/
theorem potential (hk : 0 < K) (hc : 0 < C)
    (bound : K * length ≤ C + p j - p i) :
    length ≤ C / K * (1 + p j / C - p i / C) := by
  calc
    length ≤ (C + p j - p i) / K := (le_div_iff₀' hk).mpr bound
    _ = _ := by field_simp

/-- If costs are rounded down, use them directly for the cycle lower bound. -/
theorem roundedCycle {costs : ℕ → ℝ} (nonempty : 0 < n) (closed : path n = path 0)
    (lower : ∀ t ∈ range n, costs t / unit ≤ d t)
    (step : ∀ t ∈ range n, d t ≤ v * (1 + b (path (t+1)) - b (path t))) :
    (∑ t ∈ range n, costs t) / (unit * n) ≤ v := by
  rw [← div_div, div_eq_mul_inv _ unit, sum_mul]
  simp_rw [← div_eq_mul_inv]
  exact cycle (b := b) nonempty closed (fun t ht => (lower t ht).trans (step t ht))

/-- Apply the potential check to the top of the rounding interval. -/
theorem roundedPotential (hk : 0 < K) (hc : 0 < C) (hu : 0 < unit)
    (upper : length ≤ (cost + 1) / unit)
    (bound : K * (cost + 1) ≤ C + p j - p i) :
    length ≤ C / (K * unit) * (1 + p j / C - p i / C) := by
  have h := div_le_div_of_nonneg_right (potential hk hc bound) hu.le
  exact (upper.trans h).trans_eq (by ring)

/-- A check on the floors instead costs at most one extra unit of
rounding per jump. The same potential is divided by the new numerator. -/
theorem fromFloors (hk : 0 < K) (hc : 0 < C) (hu : 0 < unit)
    (upper : length ≤ (cost + 1) / unit)
    (bound : K * cost ≤ C + p j - p i) :
    length ≤ (C + K) / (K * unit) * (1 + p j / (C + K) - p i / (C + K)) := by
  apply roundedPotential hk (add_pos hc hk) hu upper
  linarith

assert_no_sorry cycle
assert_no_sorry potential
assert_no_sorry roundedCycle
assert_no_sorry roundedPotential
assert_no_sorry fromFloors
#print axioms cycle
#print axioms potential
#print axioms roundedCycle
#print axioms roundedPotential
#print axioms fromFloors

end Shuttle.Relays.Clock
