import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite sampled surveys. The source, signs, support of both surveys
and physical interpretations of their weights are independent premises. -/

namespace ReciprocalSeam.Rigidity

variable {ι : Type*} [Fintype ι]

/-- Equality in a positive weighted comparison with ordered denominators. -/
theorem same_denominators (w p q : ι → ℝ) (hw : ∀ i, 0 < w i)
    (hp : ∀ i, 0 < p i) (order : ∀ i, p i ≤ q i)
    (matched : (∑ i, w i / p i) = ∑ i, w i / q i) :
    ∀ i, p i = q i := by
  have h := (Finset.sum_eq_sum_iff_of_le
    (s := Finset.univ) (f := fun i => w i / q i) (g := fun i => w i / p i)
    (fun i _ => div_le_div_of_nonneg_left (hw i).le (hp i) (order i))).mp matched.symm
  intro i
  apply le_antisymm (order i)
  by_contra! hlt
  exact (div_lt_div_of_pos_left (hw i) (hp i) hlt).ne (h i (Finset.mem_univ i))

/-- y is the local radial derivative, N the clock ratio, and v the
positive reference derivative. The sign on N is equivalent to D ≥ 0. -/
theorem surveys (o : ι) (x y N v a b : ι → ℝ) (u : ℝ)
    (hx : ∀ i, 1 ≤ x i) (hy : ∀ i, 0 < y i) (hv : ∀ i, 0 < v i)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (ref : ∀ i, v i ^ 2 = 1 - 2*u / x i)
    (mass : ∀ i, u ≤ x i * (1 - y i ^ 2) / 2)
    (clock : ∀ i, y i ≤ N i * y o)
    (length : (∑ i, a i / y i) = ∑ i, a i / v i)
    (echo : (∑ i, b i / (y i * (N i * y o))) = ∑ i, b i / v i ^ 2) :
    ∀ i, y i = Real.sqrt (1 - 2*u / x i) ∧ N i = y i / y o := by
  have ord : ∀ i, y i ≤ v i := by
    intro i
    have pos := lt_of_lt_of_le zero_lt_one (hx i)
    have h : 2*u / x i ≤ 1 - y i ^ 2 := by
      rw [div_le_iff₀ pos]
      linarith only [mass i]
    nlinarith [ref i, hv i, hy i]
  have same := same_denominators a y v ha hy ord length
  have eq := same_denominators b (fun i => y i ^ 2) (fun i => y i * (N i * y o))
    hb (fun i => pow_pos (hy i) 2)
    (fun i => by simpa only [sq] using mul_le_mul_of_nonneg_left (clock i) (hy i).le)
    (by rw [echo]; simp_rw [same])
  intro i
  constructor
  · rw [← ref i, Real.sqrt_sq (hv i).le, same i]
  · rw [eq_div_iff (hy o).ne']
    have e : y i ^ 2 = y i * (N i * y o) := eq i
    rw [sq] at e
    exact (mul_left_cancel₀ (hy i).ne' e).symm

/-- The two endpoint differences give the same positive release score.
No derivative between samples is asserted. -/
theorem endpoint (x z u y₀ y₁ y₂ N₁ N₂ : ℝ) (hu : 0 < u)
    (hx : 0 < x) (order : x < z) (base : 0 < y₀)
    (f₁ : y₁ ^ 2 = 1 - 2*u/x) (f₂ : y₂ ^ 2 = 1 - 2*u/z)
    (n₁ : N₁ = y₁/y₀) (n₂ : N₂ = y₂/y₀) :
    (y₂ ^ 2 - y₁ ^ 2) / (2 * (z-x)) = u / (x*z) ∧
    y₀ ^ 2 * (N₂ ^ 2 - N₁ ^ 2) / (2 * (z-x)) = u / (x*z) ∧
    0 < u / (x*z) := by
  have hz := hx.trans order
  have diff : 0 < z-x := sub_pos.mpr order
  have step : (y₂ ^ 2 - y₁ ^ 2) / (2 * (z-x)) = u / (x*z) := by
    rw [f₁, f₂]
    field_simp
    ring
  refine ⟨step, ?_, div_pos hu (mul_pos hx hz)⟩
  rw [← step, n₁, n₂, div_pow, div_pow, mul_sub,
      mul_div_cancel₀ _ (pow_pos base 2).ne', mul_div_cancel₀ _ (pow_pos base 2).ne']

assert_no_sorry same_denominators
assert_no_sorry surveys
assert_no_sorry endpoint

end ReciprocalSeam.Rigidity
