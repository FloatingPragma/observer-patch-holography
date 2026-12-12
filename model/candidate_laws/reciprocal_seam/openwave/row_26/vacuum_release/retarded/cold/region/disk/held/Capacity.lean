import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Operational hypotheses are in NOTE.md. S denotes a source entropy
increment or its slope. All costs use nats. -/
namespace ReciprocalSeam.Held
set_option autoImplicit false

/-- The output count limit and a code with small deficit trap the loss
in rate. The code need not attain capacity. -/
theorem capacity (top blank source old new achieved output err : ℝ)
    (sat : old = top - blank) (cap : new ≤ top - source)
    (code : achieved = output - source) (lower : achieved ≤ new)
    (thermal : top - output ≤ err) :
    0 ≤ (old-new) - (source-blank) ∧
    (old-new) - (source-blank) ≤ err := by
  constructor <;> linarith

/-- R is blank areal radius, u is η times the volume change,
e is the entropy balance after matching volume. -/
theorem matchVolume (R S A u e : ℝ) (rate : S + A = 0)
    (move : R * e = R * (S + A) - 2*u) :
    R * e = -2*u := by linear_combination move + R * rate

/-- First order of dV = area times radial thickness. The optical
term compares radial delay with angular length on one clock. -/
theorem strip (S A u v w t o : ℝ)
    (balance : S + A = 0) (volume : v-u = w * (A + t))
    (optical : 2*t = A + 2*o) :
    2*(v-u) = w * (2*o - 3*S) := by
  linear_combination 2*volume + w*optical + 3*w*balance

/-- The unknown inner volume perturbation cancels. -/
theorem shell {I : Type*} [Fintype I] (a b ua ub ea eb : ℝ)
    (width entropy optical : I → ℝ)
    (ha : a*ea = -2*ua) (hb : b*eb = -2*ub)
    (coarea : 2*(ub-ua) =
      ∑ i, width i * (2*optical i - 3*entropy i)) :
    b*eb - a*ea = ∑ i, width i * (3*entropy i - 2*optical i) := by
  rw [ha, hb, show -2*ub - -2*ua = -(2*(ub-ua)) by ring, coarea,
      ← Finset.sum_neg_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem resolution {I : Type*} [Fintype I] (a b ea eb s m : ℝ)
    (width entropy : I → ℝ) (ha : 0 < a) (hb : 0 < b)
    (positive : ∀ i, 0 ≤ width i) (floor : ∀ i, s ≤ entropy i)
    (size : ∑ i, width i = b-a)
    (flat : b*eb - a*ea = ∑ i, width i * (3 * entropy i))
    (first : -m ≤ ea) (second : eb ≤ m) :
    3*(b-a)*s ≤ (a+b)*m := by
  have h : (∑ i, width i * (3*s)) ≤ ∑ i, width i * (3*entropy i) := by
    apply Finset.sum_le_sum
    intro i _
    exact mul_le_mul_of_nonneg_left (by linarith [floor i]) (positive i)
  rw [← Finset.sum_mul, size, ← flat] at h
  nlinarith [mul_le_mul_of_nonneg_left first ha.le, mul_le_mul_of_nonneg_left second hb.le]

/-- Run down a single branch of an adaptive experiment. Each outcome
selects its own trace-decreasing operation. The record determines which
operation the next appointment uses. -/
def word {X Y : Type*} (step : List Y → Y → X → X)
    (history : List Y) (initial : X) : List Y → X
  | [] => initial
  | y :: ys => word step (y :: history) (step history y initial) ys

/-- Trace of an unnormalized branch equals the joint probability.
Intertwining includes the blank/held step and each exterior operation.
The input hypotheses are proved analytically for the Weyl displacement. -/
theorem exterior {X Y : Type*} (move : X → X)
    (weight : X → ℝ) (blank held : List Y → Y → X → X)
    (invariant : ∀ x, weight (move x) = weight x)
    (step : ∀ h y x, held h y (move x) = move (blank h y x))
    (h : List Y) (x : X) (obs : List Y) :
    weight (word held h (move x) obs) = weight (word blank h x obs) := by
  induction obs generalizing h x with
  | nil => exact invariant x
  | cons a tail ih =>
    rw [word, word, step]
    exact ih _ _

assert_no_sorry exterior

assert_no_sorry capacity
assert_no_sorry matchVolume
assert_no_sorry strip
assert_no_sorry shell
assert_no_sorry resolution
end ReciprocalSeam.Held
