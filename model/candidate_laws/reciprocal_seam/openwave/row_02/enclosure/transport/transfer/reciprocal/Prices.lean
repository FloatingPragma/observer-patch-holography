import Mathlib.Data.Real.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Each seam occurs once. Express all prices in the same units as the squared
readings, or rescale each seam by 1/6 for the calibrated /36 work convention. -/

open scoped Matrix

namespace ReciprocalSeam.Row02.Reciprocal

variable {S V : Type*} [Fintype S] [Fintype V]

def sq (g : S → ℝ) : ℝ := g ⬝ᵥ g

/-- The difference of the two stationary gradients is orthogonal to the
    residual if the booking carries the observed change in outward sums. -/
theorem residual_orthogonal (D : Matrix V S ℝ) (a b w : S → ℝ) (u v : V → ℝ)
    (ha : a = Dᵀ *ᵥ u) (hb : b = Dᵀ *ᵥ v) (transfer : D *ᵥ w = D *ᵥ (b-a)) :
    (b-a) ⬝ᵥ (w-(b-a)) = 0 := by
  have closed : D *ᵥ (w-(b-a)) = 0 := by
    rw [Matrix.mulVec_sub, transfer, sub_self]
  have h : b-a = Dᵀ *ᵥ (v-u) := by rw [Matrix.mulVec_sub, ha, hb]
  conv_lhs => lhs; rw [h]
  rw [Matrix.mulVec_transpose, ← Matrix.dotProduct_mulVec, closed, dotProduct_zero]

/-- Opposite bookings on separately stationary starts cancel arbitrary
    endpoint prices, provided they reverse with the same endpoints. -/
theorem reciprocal_price (a b w : S → ℝ) (ma mb forward reverse : ℝ)
    (orth : (b-a) ⬝ᵥ (w-(b-a)) = 0)
    (hf : forward = 2 * (a ⬝ᵥ w) + sq w + mb - ma)
    (hr : reverse = -2 * (b ⬝ᵥ w) + sq w + ma - mb) :
    (forward + reverse)/2 = sq w - sq (b-a) := by
  rw [dotProduct_sub, sub_eq_zero, sub_dotProduct] at orth
  change b ⬝ᵥ w - a ⬝ᵥ w = sq (b-a) at orth
  linarith

/-- When each of four sites carries -3 once and +1 three times, the
    summed outward charge vanishes sitewise, so the gradients are centred. -/
theorem gradients_sum_zero (D : Matrix V S ℝ) (a b c d : S → ℝ)
    (u v x y : V → ℝ) (ha : a = Dᵀ *ᵥ u) (hb : b = Dᵀ *ᵥ v)
    (hc : c = Dᵀ *ᵥ x) (hd : d = Dᵀ *ᵥ y)
    (cuts : D *ᵥ a + D *ᵥ b + D *ᵥ c + D *ᵥ d = 0) :
    a + b + c + d = 0 := by
  have closed : D *ᵥ (a+b+c+d) = 0 := by
    simpa only [Matrix.mulVec_add] using cuts
  have grad : a+b+c+d = Dᵀ *ᵥ (u+v+x+y) := by
    simp only [ha, hb, hc, hd, Matrix.mulVec_add]
  suffices hz : (a+b+c+d) ⬝ᵥ (a+b+c+d) = 0 by
    funext i
    unfold dotProduct at hz
    have hi := (Finset.sum_eq_zero_iff_of_nonneg
      (fun _ _ => mul_self_nonneg _)).mp hz i (Finset.mem_univ i)
    simpa using hi
  conv_lhs => lhs; rw [grad]
  rw [Matrix.mulVec_transpose, ← Matrix.dotProduct_mulVec, closed, dotProduct_zero]

/-- Choose any placement as a. Its three incident squared distances and
    the sum of all six squared distances determine its stationary work. -/
theorem four_prices (a b c d : S → ℝ) (centred : a+b+c+d = 0) :
    sq a = (sq (a-b) + sq (a-c) + sq (a-d))/4 -
      (sq (a-b) + sq (a-c) + sq (a-d) + sq (b-c) + sq (b-d) + sq (c-d))/16 := by
  have h : 16 * sq a = 4 * (sq (a-b) + sq (a-c) + sq (a-d)) -
      (sq (a-b) + sq (a-c) + sq (a-d) + sq (b-c) + sq (b-d) + sq (c-d)) := by
    unfold sq dotProduct
    simp only [← Finset.sum_add_distrib, Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    have hi : a i + b i + c i + d i = 0 := congrFun centred i
    simp only [Pi.sub_apply]
    rw [show d i = -(a i + b i + c i) by linarith]
    ring
  linarith

end ReciprocalSeam.Row02.Reciprocal
