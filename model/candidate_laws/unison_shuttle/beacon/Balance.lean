import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-! The measured edge contrast in BALANCE_PLAN.md. Each i identifies
one opening after consolidating repeated uses of the same meter.
An exact check on the integer weights removes arbitrary fixed edge
offsets and time-dependent differences of home potentials.

The theorem `measured` supplies the contrast premise of
`Shuttle.Focus.fixed` in ../propagation/Focus.lean, with the same
sample set, cast weights and residual as the detector signal.
The physical flux, area, energy and optical premises remain separate. -/

namespace Shuttle.Beacon.Balance

open Finset

variable {ι Edge Time Home : Type*} [DecidableEq Edge] [DecidableEq Time] [DecidableEq Home]
variable {s : Finset ι} {w : ι → ℤ} {edge : ι → Edge} {time : ι → Time}
  {lo hi : Edge → Home}

/-- Both checks use integers. Missing samples may equivalently have weight zero. -/
structure Balanced (s : Finset ι) (w : ι → ℤ) (edge : ι → Edge) (time : ι → Time)
    (lo hi : Edge → Home) : Prop where
  centred : ∀ e, (∑ i ∈ s with edge i = e, w i) = 0
  closed : ∀ k : Time × Home,
    (∑ i ∈ s with (time i, hi (edge i)) = k, w i) =
    ∑ i ∈ s with (time i, lo (edge i)) = k, w i

/-- Group an arbitrary weighted reading by its address. -/
theorem regroup {K : Type*} [DecidableEq K] {keys : Finset K} {key : ι → K}
    (covers : ∀ i ∈ s, key i ∈ keys) (w : ι → ℤ) (value : K → ℝ) :
    (∑ i ∈ s, (w i : ℝ) * value (key i)) =
      ∑ k ∈ keys, (↑(∑ i ∈ s with key i = k, w i) : ℝ) * value k := by
  rw [← sum_fiberwise_of_maps_to covers]
  refine sum_congr rfl fun k _ => ?_
  rw [Int.cast_sum, sum_mul]
  exact sum_congr rfl fun i hi => by rw [(mem_filter.mp hi).2]

theorem offset (h : Balanced s w edge time lo hi) (b : Edge → ℝ) :
    (∑ i ∈ s, (w i : ℝ) * b (edge i)) = 0 := by
  have covers : ∀ i ∈ s, edge i ∈ s.image edge := fun _ h => mem_image_of_mem edge h
  rw [regroup covers]
  exact sum_eq_zero fun e _ => by rw [h.centred e, Int.cast_zero, zero_mul]

theorem gradient (h : Balanced s w edge time lo hi) (φ : Time → Home → ℝ) :
    (∑ i ∈ s, (w i : ℝ) * (φ (time i) (hi (edge i)) - φ (time i) (lo (edge i)))) = 0 := by
  let dst (i : ι) := (time i, hi (edge i))
  let src (i : ι) := (time i, lo (edge i))
  let keys := s.image dst ∪ s.image src
  have hd : ∀ i ∈ s, dst i ∈ keys := fun _ h => mem_union_left _ (mem_image_of_mem dst h)
  have hs : ∀ i ∈ s, src i ∈ keys := fun _ h => mem_union_right _ (mem_image_of_mem src h)
  simp_rw [mul_sub, sum_sub_distrib]
  apply sub_eq_zero.mpr
  let value (k : Time × Home) := φ k.1 k.2
  refine (regroup hd w value).trans ((sum_congr rfl ?_).trans (regroup hs w value).symm)
  intro k _
  exact congrArg (fun z : ℤ => (z : ℝ) * value k) (h.closed k)

/-- The clipping or noise bound giving L applies to the ideal contrast.
Every choice of nuisance values preserves that same lower bound. -/
theorem measured (h : Balanced s w edge time lo hi) {y : ι → ℝ} {L : ℝ}
    (reading : L ≤ ∑ i ∈ s, (w i : ℝ) * y i)
    (b : Edge → ℝ) (φ : Time → Home → ℝ) :
    L ≤ ∑ i ∈ s, (w i : ℝ) * (y i - b (edge i) -
      (φ (time i) (hi (edge i)) - φ (time i) (lo (edge i)))) := by
  simp_rw [mul_sub, sum_sub_distrib, offset h b, sub_zero]
  have g := gradient h φ
  simp_rw [mul_sub, sum_sub_distrib] at g
  rw [g, sub_zero]
  exact reading

/-- A uniform bound on squared signal after removing both nuisance terms. -/
theorem lower (h : Balanced s w edge time lo hi) {y : ι → ℝ} {L B : ℝ}
    (positive : 0 < L) (size : 0 < B)
    (reading : L ≤ ∑ i ∈ s, (w i : ℝ) * y i)
    (norm : ∑ i ∈ s, (w i : ℝ) ^ 2 = B)
    (b : Edge → ℝ) (φ : Time → Home → ℝ) :
    L ^ 2 / B ≤ ∑ i ∈ s, (y i - b (edge i) -
      (φ (time i) (hi (edge i)) - φ (time i) (lo (edge i)))) ^ 2 := by
  apply (div_le_iff₀' size).mpr
  rw [← norm]
  exact (pow_le_pow_left₀ positive.le (measured h reading b φ) 2).trans
    (sum_mul_sq_le_sq_mul_sq s (fun i => (w i : ℝ)) _)

assert_no_sorry regroup
assert_no_sorry offset
assert_no_sorry gradient
assert_no_sorry measured
assert_no_sorry lower
#print axioms regroup
#print axioms offset
#print axioms gradient
#print axioms measured
#print axioms lower

end Shuttle.Beacon.Balance
