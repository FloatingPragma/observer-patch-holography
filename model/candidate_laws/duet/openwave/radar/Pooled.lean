import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Saturation of a paired clock reading

The comparison assumes a decreasing rate with a fixed complementary
product on each tested pair. Both readings of a pair have the same
weight. The rate law and the identification of paired readings are
external inputs. The proof concerns exact probabilities.
-/

namespace OPH.Duet.Pooled

def deficit (rate : ℝ → ℝ) (x : ℝ) : ℝ :=
  rate 0 + rate 1 - (rate x + rate (1 - x))

/-- The sum of the two replies has its endpoint value only at an endpoint. -/
theorem single {rate : ℝ → ℝ} {x : ℝ}
    (dec : StrictAntiOn rate (Set.Icc 0 1)) (pos : 0 < rate 1)
    (inside : x ∈ Set.Icc (0 : ℝ) 1)
    (paired : rate x * rate (1 - x) = rate 1 * rate 0) :
    deficit rate x = (rate 0 - rate x) * (rate x - rate 1) / rate x ∧
    0 ≤ deficit rate x ∧ (deficit rate x = 0 ↔ x = 0 ∨ x = 1) := by
  have lo : (0 : ℝ) ∈ Set.Icc (0 : ℝ) 1 := ⟨le_rfl, zero_le_one⟩
  have hi : (1 : ℝ) ∈ Set.Icc (0 : ℝ) 1 := ⟨zero_le_one, le_rfl⟩
  have a := dec.antitoneOn inside hi inside.2
  have b := dec.antitoneOn lo inside inside.1
  have hp := pos.trans_le a
  have factor : deficit rate x = (rate 0 - rate x) * (rate x - rate 1) / rate x := by
    apply (eq_div_iff hp.ne').mpr
    unfold deficit
    linear_combination -paired
  refine ⟨factor, ?_, ?_⟩
  · rw [factor]
    exact div_nonneg (mul_nonneg (sub_nonneg.mpr b) (sub_nonneg.mpr a)) hp.le
  · rw [factor, div_eq_zero_iff, or_iff_left hp.ne', mul_eq_zero,
      sub_eq_zero, sub_eq_zero, dec.injOn.eq_iff lo inside, dec.injOn.eq_iff inside hi,
      eq_comm (a := 0) (b := x)]

/-- Rates may vary between pairs. Zero-weight cases impose no endpoint condition. -/
theorem pooled {ι : Type*} (S : Finset ι) (w x : ι → ℝ) (rate : ι → ℝ → ℝ)
    (weights : ∀ i ∈ S, 0 ≤ w i)
    (dec : ∀ i ∈ S, StrictAntiOn (rate i) (Set.Icc 0 1))
    (pos : ∀ i ∈ S, 0 < rate i 1)
    (inside : ∀ i ∈ S, x i ∈ Set.Icc (0 : ℝ) 1)
    (paired : ∀ i ∈ S, rate i (x i) * rate i (1 - x i) = rate i 1 * rate i 0) :
    0 ≤ ∑ i ∈ S, w i * deficit (rate i) (x i) ∧
    ((∑ i ∈ S, w i * deficit (rate i) (x i)) = 0 ↔
      ∀ i ∈ S, 0 < w i → x i = 0 ∨ x i = 1) := by
  have localBound (i : ι) (h : i ∈ S) := single (dec i h) (pos i h) (inside i h) (paired i h)
  have nn (i : ι) (h : i ∈ S) : 0 ≤ w i * deficit (rate i) (x i) :=
    mul_nonneg (weights i h) (localBound i h).2.1
  refine ⟨Finset.sum_nonneg nn, ?_⟩
  rw [Finset.sum_eq_zero_iff_of_nonneg nn]
  constructor
  · intro h i hi hp
    exact (localBound i hi).2.2.mp ((mul_eq_zero.mp (h i hi)).resolve_left hp.ne')
  · intro h i hi
    rcases (weights i hi).eq_or_lt with hw | hw
    · exact mul_eq_zero.mpr (Or.inl hw.symm)
    · exact mul_eq_zero.mpr (Or.inr ((localBound i hi).2.2.mpr (h i hi hw)))

assert_no_sorry single
assert_no_sorry pooled

end OPH.Duet.Pooled
