import Mathlib.Analysis.Convex.DoublyStochasticMatrix
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Sender readings from occupation before the first return

E can consist of functions of a transient record or of operator effects.
K carries the continuation killed on return. The launch law ν is taken
after a successful departure. The occupation μ counts visits before
return, including the initial one. The balance equation, the reward
recursion and finiteness of the expectations are external premises.
Only μ needs to be additive for this implication.
-/

namespace OPH.Duet.Occupation

variable {E : Type*} [AddCommMonoid E] {K : E → E} {μ : E →+ ℝ} {ν : E → ℝ}

/-- The launch expectation equals the accumulated immediate rewards.
Examples include a chosen return port and the sender's count of ticks. -/
theorem reward (balance : ∀ g, μ g = ν g + μ (K g))
    {f r : E} (value : f = r + K f) : ν f = μ r := by
  have h : ν f + μ (K f) = μ r + μ (K f) := calc
    _ = μ f := (balance f).symm
    _ = μ (r + K f) := congrArg μ value
    _ = _ := map_add μ _ _
  exact add_right_cancel h

variable {P : Matrix (Fin 3) (Fin 3) ℝ}

/-- P i j is the probability of return through j given departure via i.
Normalization of each row is a separate assumption of certain return.
Equal reward masses need no supplied normalization. -/
theorem three_ports (balance : ∀ g, μ g = ν g + μ (K g))
    {f r : Fin 3 → E} (value : ∀ j, f j = r j + K (f j))
    (uniform : ∀ j, ν (f j) = (∑ i, P i j) / 3)
    (same : ∀ j k, μ (r j) = μ (r k))
    (prob : ∀ i j, 0 ≤ P i j) (rows : ∀ i, ∑ j, P i j = 1) :
    P ∈ doublyStochastic ℝ (Fin 3) := by
  apply mem_doublyStochastic_iff_sum.mpr
  refine ⟨prob, rows, ?_⟩
  intro j
  have eq (k : Fin 3) : ∑ i, P i k = ∑ i, P i j := by
    linarith [uniform k, uniform j, reward balance (value k),
      reward balance (value j), same k j]
  have all : (∑ k, ∑ i, P i k) = 3 := by
    rw [Finset.sum_comm]
    simp [rows]
  rw [Fin.sum_univ_three, eq 0, eq 1, eq 2] at all
  linarith

/-- A uniform return port does not impose reciprocity. The three signed
off-diagonal differences around the cycle give a single circulation. -/
theorem circulation (h : P ∈ doublyStochastic ℝ (Fin 3)) :
    P 0 1 - P 1 0 = P 1 2 - P 2 1 ∧
    P 1 2 - P 2 1 = P 2 0 - P 0 2 := by
  have rows := sum_row_of_mem_doublyStochastic h
  have cols := sum_col_of_mem_doublyStochastic h
  simp only [Fin.sum_univ_three] at rows cols
  constructor
  · linarith [rows 1, cols 1]
  · linarith [rows 2, cols 2]

assert_no_sorry reward
assert_no_sorry three_ports
assert_no_sorry circulation

end OPH.Duet.Occupation
