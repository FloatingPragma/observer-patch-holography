import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Which fractional changes are compatible with an integer endpoint bill?

These are local arithmetic implications. The physical inputs are a readable
unit-probe difference, the bill of the first split and the bill formula for
each subsequent repair. No statement assumes that a split is reachable.
-/

namespace OPH.Duet.PairLock

def Whole (x : ℝ) : Prop := ∃ n : ℤ, x = n

/-- On the unit interval, a single strictly increasing edge cost can give
an integer difference for a nontrivial residual only at the midpoint. -/
theorem residual {W : ℝ → ℝ} {r : ℝ} (inc : StrictMonoOn W (Set.Icc 0 1))
    (zero : W 0 = 0) (one : W 1 = 1) (lo : 0 < r) (hi : r < 1)
    (bill : Whole (W (1 - r) - W r)) : r = 1 / 2 := by
  have inside (x : ℝ) (hx : 0 < x) (hx' : x < 1) : 0 < W x ∧ W x < 1 := by
    have mem : x ∈ Set.Icc (0 : ℝ) 1 := ⟨hx.le, hx'.le⟩
    exact ⟨zero ▸ inc ⟨le_rfl, zero_le_one⟩ mem hx,
      one ▸ inc mem ⟨zero_le_one, le_rfl⟩ hx'⟩
  have hr := inside r lo hi
  have hs := inside (1-r) (by linarith) (by linarith)
  obtain ⟨n, hn⟩ := bill
  have a : (-1 : ℤ) < n := by
    have h : (-1 : ℝ) < n := by linarith
    exact_mod_cast h
  have b : n < (1 : ℤ) := by
    have h : (n : ℝ) < 1 := by linarith
    exact_mod_cast h
  have h : n = 0 := by omega
  rw [h, Int.cast_zero] at hn
  have eq := inc.injOn ⟨by linarith, by linarith⟩ ⟨lo.le, hi.le⟩ (sub_eq_zero.mp hn)
  linarith

/-- If the fractional load and edge have a common price, the first
split costs three copies at each endpoint. Their sum can be an integer
strictly between zero and three, whereas twice that price cannot. -/
theorem common {w : ℝ} (lo : 0 < w) (hi : w < 1)
    (first : Whole (2*w + w)) : Whole (3*w) ∧ ¬ Whole (2*w) := by
  obtain ⟨n, hn⟩ := first
  refine ⟨⟨n, by linarith⟩, ?_⟩
  rintro ⟨m, hm⟩
  have a : (m : ℝ) < n := by linarith
  have b : (n : ℝ) < m + 1 := by linarith
  have a' : m < n := by exact_mod_cast a
  have b' : n < m + 1 := by exact_mod_cast b
  omega

/-- After an integral first split, every integral endpoint bill changes
the fractional load flag and edge flag together. This condition is also
sufficient for integrality. No further price bounds are needed here. -/
theorem lock {h w : ℝ} {dL dE : ℤ} (first : Whole (2*h + w))
    (nonintegral : ¬ Whole (2*w)) (load : -1 ≤ dL ∧ dL ≤ 1)
    (edge : -1 ≤ dE ∧ dE ≤ 1) :
    Whole (2*h*dL + w*dE) ↔ dL = dE := by
  obtain ⟨n, hn⟩ := first
  constructor
  · rintro ⟨m, hm⟩
    have rem : w * ((dE - dL : ℤ) : ℝ) = ((m - n*dL : ℤ) : ℝ) := by
      rw [Int.cast_sub, Int.cast_sub, Int.cast_mul, ← hn, ← hm]
      ring
    by_contra hne
    apply nonintegral
    have cases' : dE - dL = 1 ∨ dE - dL = -1 ∨ dE - dL = 2 ∨ dE - dL = -2 := by omega
    rcases cases' with c | c | c | c
    · refine ⟨2*(m - n*dL), ?_⟩
      rw [c, Int.cast_one] at rem
      rw [Int.cast_mul, Int.cast_ofNat, ← rem]
      ring
    · refine ⟨-(2*(m - n*dL)), ?_⟩
      rw [c, Int.cast_neg, Int.cast_one] at rem
      rw [Int.cast_neg, Int.cast_mul, Int.cast_ofNat, ← rem]
      ring
    · refine ⟨m - n*dL, ?_⟩
      rw [c, Int.cast_ofNat] at rem
      rw [← rem, mul_comm]
    · refine ⟨-(m - n*dL), ?_⟩
      rw [c, Int.cast_neg, Int.cast_ofNat] at rem
      rw [Int.cast_neg, ← rem]
      ring
  · rintro rfl
    refine ⟨n*dL, ?_⟩
    rw [Int.cast_mul, ← hn]
    ring

assert_no_sorry residual
assert_no_sorry common
assert_no_sorry lock

end OPH.Duet.PairLock
