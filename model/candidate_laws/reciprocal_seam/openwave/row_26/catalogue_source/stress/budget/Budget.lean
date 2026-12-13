import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite reading, a decoder of the history, and their saturated information bound.
No assumption equating the decoder's uncertainty to proper area is made. -/
namespace ReciprocalSeam.CatalogueSource.RecordBudget
set_option autoImplicit false
variable {I K : Type*} [Fintype I] [Fintype K]

theorem ceiling (p q : I → ℝ) (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (mass : ∑ i, p i = ∑ i, q i)
    (tags : ∑ i, p i * Real.log (q i) = ∑ i, q i * Real.log (q i)) :
    ∑ i, p i * (-Real.log (p i)) ≤ ∑ i, q i * (-Real.log (q i)) := by
  have h : ∀ i, p i * Real.log (q i) - p i * Real.log (p i) ≤ q i - p i := by
    intro i
    have a := Real.log_le_sub_one_of_pos (div_pos (hq i) (hp i))
    rw [Real.log_div (hq i).ne' (hp i).ne'] at a
    have b := mul_le_mul_of_nonneg_left a (hp i).le
    rw [mul_sub, mul_sub, mul_one, mul_comm (p i) (_ / _), div_mul_cancel₀ _ (hp i).ne'] at b
    exact b
  have m := Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i)
  simp only [Finset.sum_sub_distrib, mass, tags] at m
  simp only [mul_neg, Finset.sum_neg_distrib]
  linarith

/-- Expected joint score with arbitrary signed weights d. For probabilities it
is the budget, for tangent weights it gives the frozen decoder response. -/
theorem split (p d : I → ℝ) (b y : K → ℝ) (order : I → Equiv.Perm K)
    (hp : ∀ i, 0 < p i) (hb : ∀ k, 0 < b k) (hy : ∀ k, 0 < y k)
    (normal : ∑ k, b k = 1) :
    (∑ i, ∑ k, d i * b (order i k) * (-Real.log (y k))) +
    (∑ i, ∑ k, d i * b (order i k) *
      (-Real.log (p i * b (order i k) / y k))) =
    (∑ i, d i * (-Real.log (p i))) + (∑ i, d i) * ∑ k, b k * (-Real.log (b k)) := by
  rw [Finset.sum_mul, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_add_distrib]
  have h : ∀ k, d i * b (order i k) * (-Real.log (y k)) +
        d i * b (order i k) * (-Real.log (p i * b (order i k) / y k)) =
        d i * (-Real.log (p i)) * b (order i k) +
        d i * (b (order i k) * (-Real.log (b (order i k)))) := by
    intro k
    rw [Real.log_div (mul_pos (hp i) (hb _)).ne' (hy k).ne',
      Real.log_mul (hp i).ne' (hb _).ne']
    ring
  simp_rw [h, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [Equiv.sum_comp (order i) b, normal, mul_one]
  exact congrArg (fun r => d i * (-Real.log (p i)) + d i * r)
    (Equiv.sum_comp (order i) (fun k => b k * (-Real.log (b k))))

theorem saturated (p q : I → ℝ) (b y : K → ℝ) (order : I → Equiv.Perm K)
    (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (hb : ∀ k, 0 < b k) (hy : ∀ k, 0 < y k) (normal : ∑ k, b k = 1)
    (mass : ∑ i, p i = ∑ i, q i)
    (tags : ∑ i, p i * Real.log (q i) = ∑ i, q i * Real.log (q i)) :
    (∑ i, ∑ k, p i * b (order i k) * (-Real.log (y k))) +
    (∑ i, ∑ k, p i * b (order i k) *
      (-Real.log (p i * b (order i k) / y k))) ≤
    (∑ i, q i * (-Real.log (q i))) + (∑ i, q i) * ∑ k, b k * (-Real.log (b k)) := by
  rw [split p p b y order hp hb hy normal, mass]
  exact add_le_add_left (ceiling p q hp hq mass tags) _

/-- Tangents preserving the masses of each reference class make the
two frozen log scores change by exactly opposite amounts. -/
theorem balanced (p d : I → ℝ) (b y : K → ℝ) (order : I → Equiv.Perm K)
    (hp : ∀ i, 0 < p i) (hb : ∀ k, 0 < b k) (hy : ∀ k, 0 < y k)
    (normal : ∑ k, b k = 1) (mass : ∑ i, d i = 0)
    (tags : ∑ i, d i * Real.log (p i) = 0) :
    (∑ i, ∑ k, d i * b (order i k) * (-Real.log (y k))) +
    (∑ i, ∑ k, d i * b (order i k) *
      (-Real.log (p i * b (order i k) / y k))) = 0 := by
  rw [split p d b y order hp hb hy normal, mass]
  simp only [mul_neg, Finset.sum_neg_distrib, tags, neg_zero, zero_mul, add_zero]

/-- In cyclic order, z is the third of the five return contacts.
The only side contact has signed voltage tau. -/
theorem return_path (v e₁ e₂ z e₄ e₅ a c d f tau : ℝ)
    (loop : v+e₁+e₂+z+e₄+e₅ = 0)
    (ha : e₂-e₁=a) (hc : z-e₂=c) (hd : e₄-z=d) (hf : e₅+tau-e₄=f) :
    5*z = -v+a+2*c-2*d-f+tau := by
  linarith

/-- The weights include the one-half transfer probability on service.
Any common offset vanishes under a contrast of fixed service frequency. -/
theorem single_price (v z q : ℝ) (path : 5*z = q-v) :
    ((v+3)^2-v^2)/72 =
    5/4 * (((z-1/3)^2-z^2)/2) + 5/36 + (q-1)/12 := by
  nlinarith

theorem one_contact (w m d : I → ℝ) (offset : ℝ)
    (fixed : ∑ i, d i = 0)
    (each : ∀ i, w i = 5/4 * m i + offset) :
    ∑ i, d i * w i = 5/4 * ∑ i, d i * m i := by
  have h : ∀ i, d i * w i = 5/4 * (d i * m i) + d i * offset := by
    intro i
    rw [each]
    ring
  simp_rw [h, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul, fixed]
  ring

assert_no_sorry return_path
assert_no_sorry single_price
assert_no_sorry one_contact
assert_no_sorry balanced
assert_no_sorry ceiling
assert_no_sorry split
assert_no_sorry saturated
end ReciprocalSeam.CatalogueSource.RecordBudget
