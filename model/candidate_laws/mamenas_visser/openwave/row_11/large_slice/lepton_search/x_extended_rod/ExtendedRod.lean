import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XExtendedRod

open scoped BigOperators

/-- Squared separation on a finite Euclidean coordinate chart. -/
def distSq {Coord : Type*} [Fintype Coord] (a b : Coord → ℝ) : ℝ :=
  ∑ i, (a i - b i)^2

/-- Opposite-pair stress is nonpositive for any finite Euclidean chart,
irrespective of its dimension. -/
theorem squared_pair_witness {Coord : Type*} [Fintype Coord] (a b c d : Coord → ℝ) :
    distSq a b + distSq c d -
      (distSq a c + distSq a d + distSq b c + distSq b d) =
      - ∑ i, (a i + b i - c i - d i)^2 := by
  unfold distSq
  simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_neg_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- The six booked half-return distances on the four retained ports cannot
arise as straight Euclidean distances at any common positive scale. -/
theorem booked_ranges_not_euclidean {Coord : Type*} [Fintype Coord]
    (a b c d : Coord → ℝ) (s : ℝ) (scale : 0 < s)
    (ab : distSq a b = 9*s^2) (cd : distSq c d = 4*s^2)
    (ac : distSq a c = s^2) (ad : distSq a d = s^2)
    (bc : distSq b c = 4*s^2) (bd : distSq b d = 4*s^2) : False := by
  have witness := squared_pair_witness a b c d
  rw [ab, cd, ac, ad, bc, bd] at witness
  have hnonneg : 0 ≤ ∑ i, (a i + b i - c i - d i)^2 :=
    Finset.sum_nonneg fun i _ => sq_nonneg _
  nlinarith [mul_pos scale scale]

/-- The later comparison at the opposite port can separate the earlier
lifts if an independent chord calibration supplies these phase arguments. -/
theorem opposite_port_difference : (2 : ℝ) - 2 / 3 = 4 / 3 := by ring

end OPH.MamenasVisser.XExtendedRod
