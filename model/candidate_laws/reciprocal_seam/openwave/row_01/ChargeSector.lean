import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Charge sectors from reciprocal seam records

Each edge has one oriented rational flux reading, with the opposite
endpoint reading its negative. An independent sharp matter reading
gives charge in integer thirds. The premise for each update is agreement
of the observed change in divergence and charge at each vertex.
-/

open scoped BigOperators

namespace ReciprocalSeam.ChargeSector

variable {V E : Type*} [DecidableEq V] [Fintype E]

def divergence (tail head : E → V) (flux : E → ℚ) (v : V) : ℚ :=
  ∑ e, ((if tail e = v then flux e else 0) -
    (if head e = v then flux e else 0))

def cutFlux (tail head : E → V) (flux : E → ℚ) (region : Finset V) : ℚ :=
  ∑ e, ((if tail e ∈ region then flux e else 0) -
    (if head e ∈ region then flux e else 0))

def gaussResidual (tail head : E → V) (flux : E → ℚ) (charge : V → ℤ) (v : V) : ℚ :=
  divergence tail head flux v - (charge v : ℚ)

/-- Local agreement of changes preserves the initial Gauss calibration. -/
theorem gaussResidual_step (tail head : E → V) (before after : E → ℚ)
    (qBefore qAfter : V → ℤ) (v : V)
    (agrees : divergence tail head after v - divergence tail head before v =
      ((qAfter v - qBefore v : ℤ) : ℚ)) :
    gaussResidual tail head after qAfter v = gaussResidual tail head before qBefore v := by
  unfold gaussResidual
  push_cast at agrees
  linarith

/-- The same initial residual holds at every finite prefix. -/
theorem gaussResidual_prefix (tail head : E → V)
    (flux : ℕ → E → ℚ) (charge : ℕ → V → ℤ)
    (agrees : ∀ n v, divergence tail head (flux (n + 1)) v - divergence tail head (flux n) v =
      ((charge (n + 1) v - charge n v : ℤ) : ℚ))
    (n : ℕ) (v : V) :
    gaussResidual tail head (flux n) (charge n) v =
      gaussResidual tail head (flux 0) (charge 0) v := by
  induction n with
  | zero => rfl
  | succ n ih =>
    exact (gaussResidual_step tail head (flux n) (flux (n + 1))
      (charge n) (charge (n + 1)) v (agrees n v)).trans ih

/-- Each interior seam enters both ends of the regional sum and cancels. -/
theorem cutFlux_eq_sum_divergence (tail head : E → V) (flux : E → ℚ)
    (region : Finset V) :
    cutFlux tail head flux region = ∑ v ∈ region, divergence tail head flux v := by
  symm
  simp_rw [divergence]
  rw [Finset.sum_comm]
  unfold cutFlux
  apply Finset.sum_congr rfl
  intro e _
  simp [Finset.sum_sub_distrib, Finset.sum_ite_eq]

/-- A calibrated cut reads the sum of the independent sharp matter readings. -/
theorem balanced_cut_eq_charge (tail head : E → V) (flux : E → ℚ) (charge : V → ℤ)
    (balance : ∀ v, gaussResidual tail head flux charge v = 0) (region : Finset V) :
    cutFlux tail head flux region = ((∑ v ∈ region, charge v : ℤ) : ℚ) := by
  rw [cutFlux_eq_sum_divergence, Int.cast_sum]
  apply Finset.sum_congr rfl
  intro v _
  exact sub_eq_zero.mp (balance v)

theorem intCast_ne_signed_three_halves (n : ℤ) :
    (n : ℚ) ≠ 3 / 2 ∧ (n : ℚ) ≠ -(3 / 2) := by
  constructor
  · intro h
    have h' : (2 : ℚ) * (n : ℚ) = (3 : ℚ) := by linarith
    have hInt : (2 : ℤ) * n = 3 := by exact_mod_cast h'
    omega
  · intro h
    have h' : (2 : ℚ) * (n : ℚ) = (-3 : ℚ) := by linarith
    have hInt : (2 : ℤ) * n = -3 := by exact_mod_cast h'
    omega

/-- Neither sign of half a unit is a sharp cut result at any calibrated prefix. -/
theorem calibrated_prefix_excludes_half (tail head : E → V)
    (flux : ℕ → E → ℚ) (charge : ℕ → V → ℤ)
    (agrees : ∀ n v, divergence tail head (flux (n + 1)) v - divergence tail head (flux n) v =
      ((charge (n + 1) v - charge n v : ℤ) : ℚ))
    (initial : ∀ v, gaussResidual tail head (flux 0) (charge 0) v = 0)
    (n : ℕ) (region : Finset V) :
    cutFlux tail head (flux n) region ≠ 3 / 2 ∧
      cutFlux tail head (flux n) region ≠ -(3 / 2) := by
  have balance (v : V) : gaussResidual tail head (flux n) (charge n) v = 0 :=
    (gaussResidual_prefix tail head flux charge agrees n v).trans (initial v)
  rw [balanced_cut_eq_charge tail head (flux n) (charge n) balance region]
  exact intCast_ne_signed_three_halves _

/-- On the independently identified one-lower-marker branch, the cut
reads the full unit exactly when that marker lies inside. -/
theorem one_marker_cut (tail head : E → V) (flux : E → ℚ) (charge : V → ℤ)
    (balance : ∀ v, gaussResidual tail head flux charge v = 0)
    (marker : V) (one : ∀ v, charge v = if v = marker then -3 else 0) (region : Finset V) :
    cutFlux tail head flux region = if marker ∈ region then -3 else 0 := by
  rw [balanced_cut_eq_charge tail head flux charge balance region]
  simp_rw [one]
  rw [Finset.sum_ite_eq']
  split_ifs <;> norm_num

/-- Two disjoint cuts cannot both read occupied on a one-marker branch. -/
theorem disjoint_cuts_one_marker (tail head : E → V) (flux : E → ℚ) (charge : V → ℤ)
    (balance : ∀ v, gaussResidual tail head flux charge v = 0)
    (marker : V) (one : ∀ v, charge v = if v = marker then -3 else 0)
    (first second : Finset V) (disjoint : Disjoint first second) :
    cutFlux tail head flux first = 0 ∨ cutFlux tail head flux second = 0 := by
  by_cases inside : marker ∈ first
  · right
    rw [one_marker_cut tail head flux charge balance marker one second,
      if_neg (Finset.disjoint_left.mp disjoint inside)]
  · left
    rw [one_marker_cut tail head flux charge balance marker one first, if_neg inside]

end ReciprocalSeam.ChargeSector
