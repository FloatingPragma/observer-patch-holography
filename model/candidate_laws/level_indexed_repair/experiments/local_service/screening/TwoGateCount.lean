import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite counting on three cyclic doors. All coordinates are rational, as in the
payment books. Each station lists its doors starting with its actual opening door.
The only input about a cleared exposure is the balance of receipts and issues at
each station. The count C is the final excess at A. It equals new receipts when A
holds its issues and the grant starts elsewhere. -/

namespace TwoGateCount

open Finset

def doorAt {α : Type*} (a b c : α) (k : ℕ) : α :=
  if k % 3 = 0 then a else if k % 3 = 1 then b else c

/-- Complete triples cancel. The two possible nonempty tails are the first
increment or minus the third. -/
theorem prefix_sum (a b c : ℚ) (hz : a + b + c = 0) (n : ℕ) :
    ∑ k ∈ range n, doorAt a b c k = doorAt 0 a (-c) n := by
  induction n with
  | zero => simp [doorAt]
  | succ n ih =>
    rw [sum_range_succ, ih]
    unfold doorAt
    split_ifs <;> first | omega | linarith

def spread (a b c : ℚ) := max |a| (max |b| |c|)

theorem tail_bound (a b c : ℚ) (n : ℕ) :
    |doorAt 0 a (-c) n| ≤ spread a b c := by
  unfold doorAt spread
  split_ifs
  · rw [abs_zero]
    exact (abs_nonneg a).trans (le_max_left _ _)
  · exact le_max_left _ _
  · rw [abs_neg]
    exact (le_max_right _ _).trans (le_max_right _ _)

variable {V F : Type*}

/-- The measured harmonicity equation, including each physical door once. -/
def Harmonic (home : F → V) (door : F → Fin 3 → V) (h : V → ℚ) : Prop :=
  ∀ v, h (door v 0) + h (door v 1) + h (door v 2) = 3 * h (home v)

def step (home : F → V) (door : F → Fin 3 → V) (h : V → ℚ) (v : F) (j : Fin 3) :=
  h (door v j) - h (home v)

def residual (home : F → V) (door : F → Fin 3 → V) (h : V → ℚ) (v : F) (n : ℕ) :=
  doorAt 0 (step home door h v 0) (-step home door h v 2) n

def radius (home : F → V) (door : F → Fin 3 → V) (h : V → ℚ) (v : F) :=
  spread (step home door h v 0) (step home door h v 1) (step home door h v 2)

def destination (door : F → Fin 3 → V) (v : F) (k : ℕ) :=
  doorAt (door v 0) (door v 1) (door v 2) k

theorem station_sum (home : F → V) (door : F → Fin 3 → V) (h : V → ℚ)
    (hh : Harmonic home door h) (v : F) (n : ℕ) :
    ∑ k ∈ range n, (h (destination door v k) - h (home v)) =
      residual home door h v n := by
  have hd (k : ℕ) : h (destination door v k) - h (home v) =
      doorAt (step home door h v 0) (step home door h v 1) (step home door h v 2) k := by
    unfold destination doorAt step
    split_ifs <;> rfl
  simp only [hd]
  apply prefix_sum
  unfold step
  linarith [hh v]

section Accounting

variable [Fintype V] [DecidableEq V] [Fintype F]

def pile (n : ℕ) (site w : V) : ℚ := if site = w then n else 0

private theorem weigh (h : V → ℚ) (n : ℕ) (site : V) :
    ∑ w, pile n site w * h w = (n : ℚ) * h site := by
  simp [pile, ite_mul]

/-- Local closing balance. Relative to its opening, each station accounts for
its own stock by adding its incoming receipts and subtracting its issues. -/
def Cleared (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (s A B K : V) (N C D E : ℕ) : Prop :=
  ∀ w, pile C A w + pile D B w + pile E K w - pile N s w =
    ∑ v, ∑ k ∈ range (issues v), (pile 1 (destination door v k) w - pile 1 (home v) w)

/-- Exact count if the last incomplete cycle of each forwarder is reported. -/
theorem signed_count (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (s A B K : V) (N C D E : ℕ) (h : V → ℚ) (hh : Harmonic home door h)
    (hA : h A = 1) (hB : h B = 0) (hK : h K = 0)
    (balance : Cleared home door issues s A B K N C D E) :
    (C : ℚ) - N * h s = ∑ v, residual home door h v (issues v) := by
  calc
    _ = ∑ w, (pile C A w + pile D B w + pile E K w - pile N s w) * h w := by
      simp [sub_mul, add_mul, sum_sub_distrib, sum_add_distrib, weigh, hA, hB, hK]
    _ = ∑ v, ∑ k ∈ range (issues v), ∑ w,
          (pile 1 (destination door v k) w - pile 1 (home v) w) * h w := by
      unfold Cleared at balance
      simp only [balance, sum_mul]
      rw [sum_comm]
      exact sum_congr rfl fun v _ => sum_comm
    _ = _ := by
      simp only [sub_mul, sum_sub_distrib, weigh, Nat.cast_one, one_mul, station_sum _ _ _ hh]

/-- Dose-independent residual bound. Neither the order of the issues among
stations nor a known opening orientation is required in the bound. -/
theorem gate_bound (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (s A B K : V) (N C D E : ℕ) (h : V → ℚ) (hh : Harmonic home door h)
    (hA : h A = 1) (hB : h B = 0) (hK : h K = 0)
    (balance : Cleared home door issues s A B K N C D E) :
    |(C : ℚ) - N * h s| ≤ ∑ v, radius home door h v := by
  rw [signed_count _ _ _ _ _ _ _ _ _ _ _ _ hh hA hB hK balance]
  exact (abs_sum_le_sum_abs _ univ).trans (sum_le_sum fun v _ => tail_bound _ _ _ _)

/-- All external admissions may be pooled site by site in one exposure. The
closing map records retained units at each boundary (zero at cleared forwarders).
No allocation of an outlet receipt to an individual grant is required. -/
def DistributedBalance (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) : Prop :=
  ∀ w, (retained w : ℚ) - funded w =
    ∑ v, ∑ k ∈ range (issues v), (pile 1 (destination door v k) w - pile 1 (home v) w)

private theorem weighted_balance (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) (h : V → ℚ)
    (balance : DistributedBalance home door issues funded retained) :
    (∑ w, (retained w : ℚ) * h w) - (∑ w, (funded w : ℚ) * h w) =
      ∑ v, ∑ k ∈ range (issues v), (h (destination door v k) - h (home v)) := by
  calc
    _ = ∑ w, ((retained w : ℚ) - funded w) * h w := by simp [sub_mul, sum_sub_distrib]
    _ = ∑ v, ∑ k ∈ range (issues v), ∑ w,
          (pile 1 (destination door v k) w - pile 1 (home v) w) * h w := by
      unfold DistributedBalance at balance
      simp only [balance, sum_mul]
      rw [sum_comm]
      exact sum_congr rfl fun v _ => sum_comm
    _ = _ := by
      simp only [sub_mul, sum_sub_distrib, weigh, Nat.cast_one, one_mul]

/-- Any harmonic boundary-weighted reading equals the weighted funding plus
one incomplete-cycle contribution from each forwarding site. -/
theorem distributed_count (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) (h : V → ℚ) (hh : Harmonic home door h)
    (balance : DistributedBalance home door issues funded retained) :
    (∑ w, (retained w : ℚ) * h w) - (∑ w, (funded w : ℚ) * h w) =
      ∑ v, residual home door h v (issues v) := by
  rw [weighted_balance _ _ _ _ _ _ balance]
  simp only [station_sum _ _ _ hh]

/-- One total error bound, independent of the number, sizes and timing of grants. -/
theorem distributed_bound (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) (h : V → ℚ) (hh : Harmonic home door h)
    (balance : DistributedBalance home door issues funded retained) :
    |(∑ w, (retained w : ℚ) * h w) - (∑ w, (funded w : ℚ) * h w)| ≤
      ∑ v, radius home door h v := by
  rw [distributed_count _ _ _ _ _ _ hh balance]
  exact (abs_sum_le_sum_abs _ univ).trans (sum_le_sum fun v _ => tail_bound _ _ _ _)

/-- If the score is nonpositive outside a proposed source set and at most
`cap` inside, a positive excess reading certifies required funding in that set. -/
theorem necessary_support (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) (h : V → ℚ) (hh : Harmonic home door h)
    (balance : DistributedBalance home door issues funded retained)
    (S : Finset V) (cap : ℚ)
    (outside : ∀ w, w ∉ S → funded w ≠ 0 → h w ≤ 0)
    (inside : ∀ w ∈ S, h w ≤ cap) :
    (∑ w, (retained w : ℚ) * h w) - (∑ v, radius home door h v) ≤
      (∑ w ∈ S, (funded w : ℚ)) * cap := by
  have bound := (abs_le.mp (distributed_bound _ _ _ _ _ _ hh balance)).2
  have site (w : V) : (funded w : ℚ) * h w ≤
      if w ∈ S then (funded w : ℚ) * cap else 0 := by
    by_cases hw : w ∈ S
    · simpa [hw] using mul_le_mul_of_nonneg_left (inside w hw) (Nat.cast_nonneg (funded w) : (0:ℚ) ≤ _)
    · simp only [hw, if_false]
      by_cases empty : funded w = 0
      · simp [empty]
      · exact mul_nonpos_of_nonneg_of_nonpos (Nat.cast_nonneg _) (outside w hw empty)
  have source := sum_le_sum (s := univ) (fun w _ => site w)
  rw [← sum_filter] at source
  simp only [filter_mem_eq_inter, univ_inter] at source
  rw [sum_mul]
  linarith

/-- A passive meter can score an edge each time it is traversed, even when
its receiver forwards the payment later. A unit reward on arrivals at one site
counts that observer's receipts. The field is now harmonic with the reward
included in each door's increment. -/
theorem passive_meter_bound (home : F → V) (door : F → Fin 3 → V) (issues : F → ℕ)
    (funded retained : V → ℕ) (h : V → ℚ) (reward : F → Fin 3 → ℚ)
    (balance : DistributedBalance home door issues funded retained)
    (zero : ∀ v, (step home door h v 0 + reward v 0) + (step home door h v 1 + reward v 1) +
      (step home door h v 2 + reward v 2) = 0) :
    |(∑ w, (retained w : ℚ) * h w) - (∑ w, (funded w : ℚ) * h w) +
      ∑ v, ∑ k ∈ range (issues v), doorAt (reward v 0) (reward v 1) (reward v 2) k| ≤
      ∑ v, spread (step home door h v 0 + reward v 0) (step home door h v 1 + reward v 1)
        (step home door h v 2 + reward v 2) := by
  rw [weighted_balance _ _ _ _ _ _ balance, ← sum_add_distrib]
  apply (abs_sum_le_sum_abs _ univ).trans
  apply sum_le_sum
  intro v _
  rw [← sum_add_distrib]
  let inc (j : Fin 3) := step home door h v j + reward v j
  have order (k : ℕ) : (h (destination door v k) - h (home v)) +
      doorAt (reward v 0) (reward v 1) (reward v 2) k =
      doorAt (inc 0) (inc 1) (inc 2) k := by
    unfold destination doorAt
    split_ifs <;> rfl
  have counted : (∑ k ∈ range (issues v), ((h (destination door v k) - h (home v)) +
      doorAt (reward v 0) (reward v 1) (reward v 2) k)) =
      ∑ k ∈ range (issues v), doorAt (inc 0) (inc 1) (inc 2) k :=
    sum_congr rfl fun k _ => order k
  rw [counted]
  have cycle : inc 0 + inc 1 + inc 2 = 0 := zero v
  rw [prefix_sum (inc 0) (inc 1) (inc 2) cycle (issues v)]
  exact tail_bound (inc 0) (inc 1) (inc 2) (issues v)

end Accounting

section Interpolation

variable (g f : V → ℚ) (A B : V)

def det := g A * f B - f A * g B

/-- Normalization at A after imposing a zero boundary at B. Swapping the two
gates gives the other prediction from the very same calibration columns. -/
def joint (w : V) := (g w * f B - f w * g B) / det g f A B

theorem normalized (hd : det g f A B ≠ 0) (K : V) (hg : g K = 0) (hf : f K = 0) :
    joint g f A B A = 1 ∧ joint g f A B B = 0 ∧ joint g f A B K = 0 := by
  refine ⟨div_self hd, ?_, ?_⟩
  · simp [joint, mul_comm (g B) (f B)]
  · simp [joint, hg, hf]

theorem joint_harmonic (home : F → V) (door : F → Fin 3 → V)
    (hg : Harmonic home door g) (hf : Harmonic home door f) :
    Harmonic home door (joint g f A B) := by
  intro v
  unfold joint
  rw [← add_div, ← add_div, ← mul_div_assoc]
  congr 1
  linear_combination f B * hg v - g B * hf v

end Interpolation

end TwoGateCount
