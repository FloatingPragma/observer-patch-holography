import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Thread, L1, home 12. Conditional finite part of ANALYTIC.md.
On the release write the neighbours remain singles up to first departure.
The comparison order follows the previous closing scores. Each bit says
whether the corresponding appointment would pass the isolated deviation.
The three bits are enumerated in score order. No law for subsequent
motion, Gaussian draws, geometric distances or clock responses is assumed.
-/

namespace Thread.Steering

inductive Rank where
  | high | middle | low
  deriving DecidableEq

open Rank

def first (a b c : Bool) : Option Rank :=
  if a then some high else if b then some middle else if c then some low else none

def releases : List (Option Rank) :=
  [false, true].flatMap fun a =>
  [false, true].flatMap fun b =>
  [false, true].map fun c => first a b c

theorem eight : releases.length = 8 ∧ releases.count (some high) = 4 ∧
    releases.count (some middle) = 2 ∧ releases.count (some low) = 1 ∧
    releases.count none = 1 := by decide

/-- At 12 the off-ring destination is 15. Staying is not a ring move. -/
def inward (r : Rank) : ℕ :=
  releases.length - releases.count none - releases.count (some r)

def reverse : Rank → Rank
  | high => low
  | middle => middle
  | low => high

/-- Rank of outlet 15 for a double. Inputs are outward readings at 8,16,15. -/
noncomputable def rank (a b c : ℝ) : Rank :=
  if a < c then (if b < c then high else middle)
  else if b < c then middle else low

/-- A vacancy negates all scores up to a common offset. For a fixed reading
triple the two signs therefore have inward frequency (9 + I_middle)/16.
Different preparations of the two signs may have different readings. -/
theorem opposite {a b c : ℝ} (ac : a ≠ c) (bc : b ≠ c) :
    rank (-a) (-b) (-c) = reverse (rank a b c) ∧
    inward (rank a b c) + inward (rank (-a) (-b) (-c)) =
      9 + (if rank a b c = middle then 1 else 0) := by
  have h : rank (-a) (-b) (-c) = reverse (rank a b c) := by
    rcases lt_or_gt_of_ne ac with u | u <;> rcases lt_or_gt_of_ne bc with v | v <;>
      simp [rank, reverse, u, v, not_lt.mpr u.le, not_lt.mpr v.le]
  refine ⟨h, ?_⟩
  rw [h]
  cases rank a b c <;> decide

/-- Permute the three realised errors x,y,z. Keep the three outward
field means a,b,c fixed, in destination order 8,16,15. -/
noncomputable def six (x y z a b c : ℝ) : List Rank :=
  [rank (x+a) (y+b) (z+c), rank (x+a) (z+b) (y+c),
   rank (y+a) (x+b) (z+c), rank (y+a) (z+b) (x+c),
   rank (z+a) (x+b) (y+c), rank (z+a) (y+b) (x+c)]

def count (vacancy : Bool) (rs : List Rank) : ℕ :=
  (rs.map fun r => inward (if vacancy then reverse r else r)).sum

private theorem top₃ {a b c : ℝ} (h : a < c) (i : b < c) : rank a b c = high := by
  simp [rank, h, i]

private theorem bottom₃ {a b c : ℝ} (h : c < a) (i : c < b) : rank a b c = low := by
  simp [rank, not_lt.mpr h.le, not_lt.mpr i.le]

private theorem mid₃ {a b c : ℝ} (h : a < c) (i : c < b) : rank a b c = middle := by
  simp [rank, h, not_lt.mpr i.le]

private theorem rev₃ {a b c : ℝ} (h : c < a) (i : b < c) : rank a b c = middle := by
  simp [rank, not_lt.mpr h.le, i]

variable {x y z a b c : ℝ}

/-- Both quiet panels and the active wide panel. Each extreme appears
twice. With the 0.002 half-bins it suffices to bound either relative
field shift by 0.026 in the quiet case or 0.596 in the wide case. -/
theorem separated (q : Bool) (ax : |a-c| < y-x) (ay : |a-c| < z-y)
    (bx : |b-c| < y-x) (by' : |b-c| < z-y) :
    count q (six x y z a b c) = 28 := by
  have xy : x < y := by linarith [abs_nonneg (a-c)]
  have yz : y < z := by linarith [abs_nonneg (a-c)]
  rw [abs_lt] at ax ay bx by'
  have eq : six x y z a b c = [high, middle, high, low, middle, low] := by
    simp only [six, List.cons.injEq, and_true]
    refine ⟨top₃ ?_ ?_, mid₃ ?_ ?_, top₃ ?_ ?_, bottom₃ ?_ ?_, rev₃ ?_ ?_,
      bottom₃ ?_ ?_⟩ <;> linarith
  rw [eq]
  cases q <;> decide

/-- Active narrow panel. The error span is at most 0.064 and the
two opposed shifts each exceed it. Either sign gives 30 of 48. -/
theorem bracketed (q : Bool) (xy : x ≤ y) (yz : y ≤ z)
    (h : (z-x < a-c ∧ z-x < c-b) ∨ (z-x < c-a ∧ z-x < b-c)) :
    count q (six x y z a b c) = 30 := by
  have eq : six x y z a b c = [middle, middle, middle, middle, middle, middle] := by
    simp only [six, List.cons.injEq, and_true]
    rcases h with ⟨u,v⟩ | ⟨u,v⟩
    · repeat' first | constructor | apply rev₃
      all_goals linarith
    · repeat' first | constructor | apply mid₃
      all_goals linarith
  rw [eq]
  cases q <;> decide

/-- The source-even contrast in C₁²/12 cancels arbitrary common additive
error, under the paired first-write shifts +1 and -1. -/
noncomputable def cost (base plus minus : ℝ) : ℝ :=
  (plus^2 + minus^2 - 2 * base^2) / 24

theorem paired (t : ℝ) : cost t (t+1) (t-1) = 1/12 := by
  unfold cost
  nlinarith

/-- Same cost, same putative clock shift, one detector-independent
map from that shift to inward excess. Such a prediction must miss
one conditional frequency by at least 1/48. Detector-dependent
calibration, or an independently measured clock, is still open. -/
theorem commonClock (clock response : ℝ → ℝ) (fine wide : ℝ) :
    1/48 ≤ |response (clock (cost fine (fine+1) (fine-1))) - (30-28)/48| ∨
    1/48 ≤ |response (clock (cost wide (wide+1) (wide-1))) - (28-28)/48| := by
  rw [paired, paired]
  by_contra! h
  obtain ⟨u,v⟩ := h
  rw [abs_lt] at u v
  linarith

assert_no_sorry eight
assert_no_sorry opposite
assert_no_sorry separated
assert_no_sorry bracketed
assert_no_sorry paired
assert_no_sorry commonClock

end Thread.Steering
