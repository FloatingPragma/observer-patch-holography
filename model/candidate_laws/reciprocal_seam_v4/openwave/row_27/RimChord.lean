import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite shell inequality and last scalar steps only. The calibration,
clock envelope, angular comparison and optical integrals are separate. -/

namespace ReciprocalSeam.RimChord

variable {ι : Type*} [Fintype ι]

/-- The mean in the outer shells dominates the whole. a and b are
the inner and outer weights, W is the optical factor minus one. -/
theorem tail (a b W : ι → ℝ) (D : ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (norm : (∑ i, a i) + (∑ i, b i) = 1)
    (order : ∀ i j, 0 < a i → 0 < b j → W i ≤ W j)
    (volume : D ≤ (∑ i, a i * W i) + (∑ i, b i * W i)) :
    (∑ i, b i) * D ≤ ∑ i, b i * W i := by
  have cross : (∑ i, a i * W i) * (∑ i, b i) ≤
      (∑ i, a i) * (∑ i, b i * W i) := by
    rw [Finset.sum_mul, Finset.sum_mul]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    rcases (ha i).eq_or_lt with h|h
    · simp [← h]
    rcases (hb j).eq_or_lt with k|k
    · simp [← k]
    linarith only [mul_le_mul_of_nonneg_left (order i j h k) (mul_nonneg (ha i) (hb j))]
  linarith only [cross, congrArg (fun v : ℝ => v * (∑ i, b i * W i)) norm,
    mul_le_mul_of_nonneg_left volume (show 0 ≤ ∑ i, b i from Finset.sum_nonneg fun i _ => hb i)]

/-- A negative radial average is forced even without a sign on tangential stress. -/
theorem pressure (w U H : ι → ℝ) (D e : ℝ) (hw : ∀ i, 0 ≤ w i)
    (volume : D ≤ ∑ i, w i * (U i - 1))
    (clock : (∑ i, w i * ((U i ^ 2 - 1) / 2 + H i)) ≤ 3 * e) :
    (∑ i, w i * H i) ≤ 3 * e - D := by
  have rel : (∑ i, w i * (U i - 1)) + (∑ i, w i * H i) ≤
      ∑ i, w i * ((U i ^ 2 - 1) / 2 + H i) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    linarith only [mul_nonneg (hw i) (sq_nonneg (U i - 1))]
  linarith only [rel, volume, clock]

/-- Replace one distribution of shell weights by another with one sign change. -/
theorem flight (w d W : ι → ℝ) (D a : ℝ)
    (mass : (∑ i, d i) = ∑ i, w i)
    (side : ∀ i, 0 ≤ (d i - w i) * (W i - a))
    (vol : D ≤ ∑ i, w i * W i) : D ≤ ∑ i, d i * W i := by
  have h : 0 ≤ ∑ i, (d i * W i - w i * W i - (d i - w i) * a) :=
    Finset.sum_nonneg fun i _ => by linarith only [side i]
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
      Finset.sum_sub_distrib, mass, sub_self, zero_mul] at h
  linarith only [h,vol]

/-- Sine 3/4. B is the sweep excess, T the flight excess over a
straight path to the same surveyed endpoint. -/
theorem margins (D B T : ℝ)
    (vol : 1335 / 1000000 ≤ D)
    (angle : 2 * (113 / 100) * (1 - (3 / 4)^3) * D / 3 - 2 * (26 / 100000) ≤ B)
    (delay : 2 * (119 / 1000) * (D - 3353 / 100000000000) /
      (1 + 3353 / 100000000000) ≤ T) :
    61 / 1000000 < B ∧ 317 / 1000000 < T := by
  rw [div_le_iff₀ (by norm_num : (0:ℝ) < 1 + 3353 / 100000000000)] at delay
  constructor <;> linarith

assert_no_sorry tail
assert_no_sorry pressure
assert_no_sorry flight
assert_no_sorry margins

end ReciprocalSeam.RimChord
