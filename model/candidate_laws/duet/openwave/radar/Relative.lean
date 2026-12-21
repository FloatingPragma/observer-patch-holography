import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Duet relative calibration and exact saturation

The input log responses and component bounds must hold in the preparation
being compared. The statements concern exact probabilities before sampling.
-/

namespace OPH.Duet.Relative

/-- Two reference log responses eliminate the common price and scale. -/
theorem calibration {β v z u w d : ℝ} (price : 0 < β) (scale : 0 < v)
    (hu : u = -β * (10*v - 5)) (hw : w = -β * (10*v - 15)) (hd : d = 4*β*v*z) :
    -5*d / (3*u - w) = z := by
  have neg : 3*u - w < 0 := by
    rw [hu, hw]
    linarith [mul_pos price scale]
  apply (div_eq_iff neg.ne).mpr
  rw [hu, hw, hd]
  ring

/-- Two positive measured ratios reach their joint upper bound exactly
when each reaches the single-ratio bound. -/
theorem product {A B E F L : ℝ} (hx : 0 < A/B) (hy : 0 < E/F)
    (h : A/B ≤ L) (k : E/F ≤ L) :
    (A*E)/(B*F) ≤ L^2 ∧ ((A*E)/(B*F) = L^2 ↔ A/B = L ∧ E/F = L) := by
  rw [← div_mul_div_comm, sq]
  have p := hy.trans_le k
  have a := mul_le_mul_of_nonneg_left k hx.le
  have b := mul_le_mul_of_nonneg_right h p.le
  constructor
  · exact a.trans b
  constructor
  · intro e
    constructor
    · by_contra hn
      exact (a.trans_lt (mul_lt_mul_of_pos_right (lt_of_le_of_ne h hn) p)).ne e
    · by_contra hn
      exact ((mul_lt_mul_of_pos_left (lt_of_le_of_ne k hn) hx).trans_le b).ne e
  · rintro ⟨r, s⟩
    rw [r, s]

/-- The same positive weights pool both replies. No distribution of the
hidden cases is needed beyond their support. -/
theorem mixture {ι : Type*} (S : Finset ι) (w a b : ι → ℝ) {L : ℝ}
    (hs : S.Nonempty) (hw : ∀ i ∈ S, 0 < w i) (hb : ∀ i ∈ S, 0 < b i)
    (hi : ∀ i ∈ S, a i / b i ≤ L) :
    (∑ i ∈ S, w i * a i) / (∑ i ∈ S, w i * b i) ≤ L ∧
    ((∑ i ∈ S, w i * a i) / (∑ i ∈ S, w i * b i) = L ↔ ∀ i ∈ S, a i / b i = L) := by
  have pos : 0 < ∑ i ∈ S, w i * b i :=
    Finset.sum_pos (fun i h => mul_pos (hw i h) (hb i h)) hs
  have nn (i : ι) (h : i ∈ S) : 0 ≤ w i * (L * b i - a i) :=
    mul_nonneg (hw i h).le (sub_nonneg.mpr ((div_le_iff₀ (hb i h)).mp (hi i h)))
  have gap : L * (∑ i ∈ S, w i * b i) - (∑ i ∈ S, w i * a i) =
      ∑ i ∈ S, w i * (L * b i - a i) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  constructor
  · rw [div_le_iff₀ pos, ← sub_nonneg, gap]
    exact Finset.sum_nonneg nn
  · rw [div_eq_iff pos.ne', eq_comm, ← sub_eq_zero, gap, Finset.sum_eq_zero_iff_of_nonneg nn]
    constructor
    · intro h i hi'
      have e := (mul_eq_zero.mp (h i hi')).resolve_left (hw i hi').ne'
      exact (div_eq_iff (hb i hi').ne').mpr (sub_eq_zero.mp e).symm
    · intro h i hi'
      rw [((div_eq_iff (hb i hi').ne').mp (h i hi')), sub_self, mul_zero]

/-- Compare the products of the positive and negative second moments
with the corresponding first moments. Equality identifies a common rate
on the entire support. No normalization of the weights is required. -/
theorem moment_product {ι : Type*} (S : Finset ι) (w a : ι → ℝ)
    (hw : ∀ i ∈ S, 0 < w i) (ha : ∀ i ∈ S, 0 < a i) :
    let P := (∑ i ∈ S, w i * a i) * (∑ i ∈ S, w i / a i)
    let Q := (∑ i ∈ S, w i * a i^2) * (∑ i ∈ S, w i / a i^2)
    P ≤ Q ∧ (P = Q ↔ ∀ i ∈ S, ∀ j ∈ S, a i = a j) := by
  intro P Q
  let gap := fun i j => (w i * a i^2) * (w j / a j^2) + (w i / a i^2) * (w j * a j^2)
      - ((w i * a i) * (w j / a j) + (w i / a i) * (w j * a j))
  have pair (i) (hi : i ∈ S) (j) (hj : j ∈ S) :
      0 ≤ gap i j ∧ (gap i j = 0 ↔ a i = a j) := by
    have x := ha i hi
    have y := ha j hj
    have h : gap i j = (a i - a j)^2 *
        (w i * w j * (a i^2 + a i * a j + a j^2) / (a i^2 * a j^2)) := by
      unfold gap
      field_simp
      ring
    have pos := div_pos (mul_pos (mul_pos (hw i hi) (hw j hj))
      (add_pos (add_pos (pow_pos x 2) (mul_pos x y)) (pow_pos y 2)))
      (mul_pos (pow_pos x 2) (pow_pos y 2))
    rw [h]
    exact ⟨mul_nonneg (sq_nonneg _) pos.le, by simp [pos.ne', sub_eq_zero]⟩
  have identity : ∑ i ∈ S, ∑ j ∈ S, gap i j = 2 * (Q - P) := by
    simp only [gap, Finset.sum_sub_distrib, Finset.sum_add_distrib,
      ← Finset.mul_sum, ← Finset.sum_mul]
    unfold P Q
    ring
  have nn (i) (hi : i ∈ S) : 0 ≤ ∑ j ∈ S, gap i j :=
    Finset.sum_nonneg (fun j hj => (pair i hi j hj).1)
  constructor
  · linarith [Finset.sum_nonneg nn]
  · have eq : P = Q ↔ ∑ i ∈ S, ∑ j ∈ S, gap i j = 0 := by
      rw [identity]
      constructor <;> intro h <;> linarith
    rw [eq, Finset.sum_eq_zero_iff_of_nonneg nn]
    refine forall_congr' fun i => forall_congr' fun hi => ?_
    rw [Finset.sum_eq_zero_iff_of_nonneg (fun j hj => (pair i hi j hj).1)]
    exact forall_congr' fun j => forall_congr' fun hj => (pair i hi j hj).2

assert_no_sorry moment_product

assert_no_sorry calibration
assert_no_sorry product
assert_no_sorry mixture

end OPH.Duet.Relative
