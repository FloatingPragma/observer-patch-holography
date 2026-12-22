import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A certificate for the largest projected moment contrast in a stationary
chart of recorded one-write jumps. Each projection and offset is fixed per
home. A certificate needs two directed flows and two potentials. It gives
no physical calibration of the angular meter or speed. -/

namespace Shuttle.Journeys.Speed

open Finset

variable {Home Arc : Type*} [Fintype Home] [DecidableEq Home] [Fintype Arc]

/-- Signed flow entering a home, less flow leaving it. -/
noncomputable def net (src dst : Arc → Home) (p : Arc → ℝ) (i : Home) : ℝ :=
  (∑ e with dst e = i, p e) - ∑ e with src e = i, p e

variable {src dst : Arc → Home} {P N : Arc → ℝ} {A x b : Home → ℝ} {v : ℝ}

theorem collect (endpoint : Arc → Home) (p : Arc → ℝ) (f : Home → ℝ) :
    (∑ i, (∑ e with endpoint e = i, p e) * f i) = ∑ e, p e * f (endpoint e) := by
  rw [← sum_fiberwise univ endpoint (fun e => p e * f (endpoint e))]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_mul]
  exact sum_congr rfl fun e he => by rw [(mem_filter.mp he).2]

/-- Convert a contrast at homes to weighted changes along arcs. -/
theorem changes (flow : ∀ i, net src dst P i = A i) (f : Home → ℝ) :
    (∑ i, A i * f i) = ∑ e, P e * (f (dst e) - f (src e)) := by
  simp_rw [← flow, net, sub_mul, mul_sub, sum_sub_distrib, collect]

theorem directed (nonneg : ∀ e, 0 ≤ P e) (flow : ∀ i, net src dst P i = A i)
    (step : ∀ e, x (dst e) - x (src e) ≤ v * (1 + b (dst e) - b (src e))) :
    (∑ i, A i * x i) ≤ v * (∑ e, P e) + v * (∑ i, A i * b i) := by
  rw [changes flow x, changes flow b, mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun e _ => ?_
  exact (mul_le_mul_of_nonneg_left (step e) (nonneg e)).trans_eq (by ring)

/-- The two flows cancel all offsets. The proof also works at speed zero. -/
theorem upper (positive : ∀ e, 0 ≤ P e) (negative : ∀ e, 0 ≤ N e)
    (forward : ∀ i, net src dst P i = A i) (reverse : ∀ i, net src dst N i = -A i)
    (step : ∀ e, |x (dst e) - x (src e)| ≤ v * (1 + b (dst e) - b (src e))) :
    2 * (∑ i, A i * x i) ≤ v * ((∑ e, P e) + ∑ e, N e) := by
  have plus := directed (x := x) (b := b) (v := v) positive forward
    (fun e => (le_abs_self _).trans (step e))
  have minus := directed (A := fun i => -A i) (x := fun i => -x i)
    (b := b) (v := v) negative reverse (fun e => by linarith [(abs_le.mp (step e)).1])
  simp only [neg_mul, mul_neg, neg_neg, sum_neg_distrib] at minus
  linarith

/-- A measured lower limit against the same x bounds the required speed. -/
theorem required {L : ℝ} (positive : ∀ e, 0 ≤ P e) (negative : ∀ e, 0 ≤ N e)
    (forward : ∀ i, net src dst P i = A i) (reverse : ∀ i, net src dst N i = -A i)
    (step : ∀ e, |x (dst e) - x (src e)| ≤ v * (1 + b (dst e) - b (src e)))
    (size : 0 < (∑ e, P e) + ∑ e, N e) (reading : L ≤ ∑ i, A i * x i) :
    2 * L / ((∑ e, P e) + ∑ e, N e) ≤ v := by
  apply (div_le_iff₀ size).mpr
  linarith [upper positive negative forward reverse step]

noncomputable def coordinate (g h : Home → ℝ) (i : Home) : ℝ := (g i - h i) / 2
noncomputable def offset (g h : Home → ℝ) (i : Home) : ℝ := -(g i + h i) / 2

variable {g h : Home → ℝ}

omit [Fintype Home] [DecidableEq Home] in
/-- Two directed potential inequalities make one placement feasible at unit speed. -/
theorem feasible {i j : Home} (hg : g j - g i ≤ 1) (hh : h j - h i ≤ 1) :
    |coordinate g h j - coordinate g h i| ≤ 1 + offset g h j - offset g h i := by
  unfold coordinate offset
  exact abs_le.mpr ⟨by linarith, by linarith⟩

omit [DecidableEq Home] in
/-- When the two potential scores match the flow totals, the unit-speed
placement realizes the upper bound on the full contrast. -/
theorem attained
    (hg : ∀ e, g (dst e) - g (src e) ≤ 1)
    (hh : ∀ e, h (dst e) - h (src e) ≤ 1)
    (pg : ∑ i, A i * g i = ∑ e, P e) (nh : ∑ i, A i * h i = -(∑ e, N e)) :
    (∀ e, |coordinate g h (dst e) - coordinate g h (src e)| ≤
      1 + offset g h (dst e) - offset g h (src e)) ∧
    2 * (∑ i, A i * coordinate g h i) = (∑ e, P e) + ∑ e, N e := by
  refine ⟨fun e => feasible (hg e) (hh e), ?_⟩
  calc
    _ = ∑ i, (A i * g i - A i * h i) := by
      rw [mul_sum]
      exact sum_congr rfl fun i _ => by unfold coordinate; ring
    _ = _ := by rw [sum_sub_distrib, pg, nh, sub_neg_eq_add]

assert_no_sorry collect
assert_no_sorry changes
assert_no_sorry directed
assert_no_sorry upper
assert_no_sorry required
assert_no_sorry feasible
assert_no_sorry attained
#print axioms collect
#print axioms changes
#print axioms directed
#print axioms upper
#print axioms required
#print axioms feasible
#print axioms attained

end Shuttle.Journeys.Speed
