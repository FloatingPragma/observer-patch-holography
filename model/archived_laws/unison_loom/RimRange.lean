import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Conditional distance and communication bounds for an observer's round rim.
The area premise, exterior interpretation and causal placement are inputs. -/
namespace Loom.RimRange
open Finset

-- Distances are in units of R, information in bits. Spare costs are nonnegative.
theorem lower {B k b r d : ℝ} (hB : 0 < B) (hb : 0 ≤ b) (hr : 0 ≤ r)
    (fits : k + b ≤ B * r^2) (outside : r ≤ d) : k ≤ B * d^2 := by
  have h : r^2 ≤ d^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left h hB.le]

-- Each leg covers at least d. There is still positive conformal time after receipt.
theorem late {B k d m z l : ℝ} (hB : 0 < B) (hd : 0 ≤ d)
    (capacity : k ≤ B*d^2) (flight : l*d ≤ m-z)
    (legs : 0 < l) (future : 0 < z) : k*l^2 < B*m^2 := by
  have h : (l*d)^2 < m^2 := by
    have : 0 ≤ l*d := by positivity
    nlinarith
  nlinarith only [mul_lt_mul_of_pos_left h hB,
    mul_le_mul_of_nonneg_right capacity (sq_nonneg l)]

-- A pair was first separated by d in its early epoch. Allow either site
-- to drift by at most v times the conformal time remaining at that epoch.
theorem leg {d v early ref length : ℝ}
    (ho : ref ≤ early) (hm : 0 ≤ d - 2*v)
    (triangle : d*early ≤ v*early + length + v*early) :
    (d - 2*v)*ref ≤ length := by
  nlinarith only [mul_le_mul_of_nonneg_left ho hm,triangle]

-- The itinerary can have uncharged steps. Arrival and waiting costs
-- telescope into the difference of two remaining conformal times.
theorem telescope (m : ℕ → ℝ) (cost : ℕ → ℝ) (n : ℕ)
    (h : ∀ i < n, cost i ≤ m i - m (i+1)) :
    ∑ i ∈ range n, cost i ≤ m 0 - m n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    have prev := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    linarith [h n (Nat.lt_succ_self _)]

theorem itinerary (m cost : ℕ → ℝ) (n : ℕ) (charge : Finset ℕ) {d : ℝ}
    (subset : charge ⊆ range n) (future : 0 < m n)
    (causal : ∀ i < n, cost i ≤ m i - m (i+1))
    (nonneg : ∀ i < n, 0 ≤ cost i)
    (width : ∀ i ∈ charge, d*m 0 ≤ cost i) :
    (charge.card : ℝ)*d < 1 := by
  have h := telescope m cost n causal
  have ha : 0 ≤ ∑ i ∈ range n, cost i :=
    Finset.sum_nonneg fun i hi => nonneg i (mem_range.mp hi)
  have hb : ∑ i ∈ charge, cost i ≤ ∑ i ∈ range n, cost i :=
    sum_le_sum_of_subset_of_nonneg subset (fun i hi _ => nonneg i (mem_range.mp hi))
  have hc : ∑ _i ∈ charge, d*m 0 ≤ ∑ i ∈ charge, cost i := sum_le_sum width
  rw [sum_const, nsmul_eq_mul] at hc
  apply lt_of_mul_lt_mul_right _ (show 0 ≤ m 0 by linarith)
  rw [one_mul,mul_assoc]
  linarith

theorem cost_ceiling {B k d n : ℝ} (hB : 0 < B) (hn : 0 ≤ n) (hd : 0 ≤ d)
    (budget : n*d < 1) (fits : k ≤ B*d^2) : k*n^2 < B := by
  have h : (n*d)^2 < 1 := by
    have : 0 ≤ n*d := by positivity
    nlinarith
  nlinarith only [mul_lt_mul_of_pos_left h hB,
    mul_le_mul_of_nonneg_right fits (sq_nonneg n)]

theorem sixteen {B d : ℝ} (hB : 0 < B) (hs : B ≤ 189) (hd : 0 ≤ d)
    (fits : 1 ≤ B*d^2) (budget : 16*d < 1) : False := by
  linarith [cost_ceiling hB (by norm_num : (0:ℝ) ≤ 16) hd budget fits]

-- At a fixed offset in bit units, a stationary or growing rim leaves
-- a full bit of slack when two exterior answers become a single answer.
theorem spare_after {A₁ A₂ b ε : ℝ} (fits : 1 + b ≤ A₁)
    (change : A₁ - A₂ ≤ ε) : 1 - ε ≤ A₂ - b := by
  linarith

-- Positive residual when a fixed area must fit both readings.
theorem two_equal {A b : ℝ} (fits : 1 + b ≤ A) :
    1 / 2 ≤ ((A - (1 + b)) + (A - b))/2 := by
  linarith

-- For both directions let the early duration be at most hi times the
-- angular chord and the late duration at least lo times the same chord.
theorem radar {s hi lo g a b c d : ℝ} (hs : 0 < s) (hg : 0 ≤ g)
    (out₁ : a ≤ hi*s) (back₁ : b ≤ hi*s) (out₂ : lo*s ≤ c)
    (back₂ : lo*s ≤ d) (gap : g*hi < lo) :
    g * ((a+b)/2) < (c+d)/2 := by
  nlinarith only [mul_le_mul_of_nonneg_left out₁ hg,
    mul_le_mul_of_nonneg_left back₁ hg, out₂, back₂, mul_lt_mul_of_pos_right gap hs]

assert_no_sorry radar
assert_no_sorry spare_after
assert_no_sorry two_equal
assert_no_sorry lower
assert_no_sorry late
assert_no_sorry leg
assert_no_sorry telescope
assert_no_sorry itinerary
assert_no_sorry cost_ceiling
assert_no_sorry sixteen
end Loom.RimRange
