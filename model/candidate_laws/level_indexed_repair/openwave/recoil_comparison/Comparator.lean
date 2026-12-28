import Mathlib

/-! An ordinal detector for photon recoil, with finite common incident menus. -/

namespace OPH.RecoilComparator

/-- In energy units, an on-shell target after elastic recoil supplies this balance. -/
theorem inverse_shift (m e y t : ℝ) (hm : 0 < m) (he : 0 < e) (hy : 0 < y)
    (balance : m * (e - y) = e * y * t) : 1 / y = 1 / e + t / m := by
  field_simp
  nlinarith

variable {ι : Type*} [Fintype ι]

noncomputable def rate (w x : ι → ℝ) (k : ι → ℝ → ℝ) (s : ℝ) : ℝ :=
  ∑ i, w i * k i (x i + s)

theorem rate_mono (w x : ι → ℝ) (k : ι → ℝ → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hk : ∀ i, Monotone (k i)) : Monotone (rate w x k) := by
  intro a b hab
  exact Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left
    (hk i (by linarith : x i + a ≤ x i + b)) (hw i))

/-- Observed ordering survives the admitted combined uncertainty in two readings. -/
theorem ordered_shifts {a b s t da db : ℝ} {f : ℝ → ℝ} (hf : Monotone f)
    (ha : a - da ≤ f s) (hb : f t ≤ b + db) (contrast : b + db < a - da) :
    t < s := by
  by_contra! h
  linarith [hf h]

theorem mass_bracket {m r t lo hi : ℝ} (hm : 0 < m) (hr : 0 < r)
    (hl : 0 < lo) (hh : 0 < hi)
    (lower : lo / r < t / m) (upper : t / m < hi / r) :
    r * t / hi < m ∧ m < r * t / lo := by
  constructor
  · apply (div_lt_iff₀ hh).mpr
    linarith [(div_lt_div_iff₀ hm hr).mp upper]
  · apply (lt_div_iff₀ hl).mpr
    linarith [(div_lt_div_iff₀ hr hm).mp lower]

/-- A single stricter soft count at equal positive angle orders the two rest masses. -/
theorem mass_order {p n t : ℝ} (hp : 0 < p) (hn : 0 < n) (ht : 0 < t)
    (h : t / n < t / p) : p < n := by
  exact lt_of_mul_lt_mul_left ((div_lt_div_iff₀ hn hp).mp h) ht.le

/-- A spectral mismatch contributes at most the positive weight surplus to a
one-sided contrast for any response between zero and one. For normalized weights
this surplus is their total variation distance. -/
theorem surplus_bound (u v g : ι → ℝ) (lo : ∀ i, 0 ≤ g i) (hi : ∀ i, g i ≤ 1) :
    ∑ i, u i * g i - ∑ i, v i * g i ≤ ∑ i, max (u i - v i) 0 := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i _
  rw [← sub_mul]
  by_cases h : 0 ≤ u i - v i
  · rw [max_eq_left h]
    exact mul_le_of_le_one_right h (hi i)
  · exact le_trans (mul_nonpos_of_nonpos_of_nonneg (le_of_not_ge h) (lo i)) (le_max_right _ _)

/-- The reciprocal photon energies telescope along a calibrated elastic history. -/
theorem repeated_shift (x : ℕ → ℝ) (t m : ℝ)
    (step : ∀ j, x (j+1) = x j + t/m) (n : ℕ) :
    x n = x 0 + (n : ℝ) * (t/m) := by
  induction n with
  | zero => simp
  | succ n ih => rw [step n, ih, Nat.cast_succ]; ring

/-- The common positive included-angle factor cancels on two matched paths. -/
theorem count_bracket {m r t k n : ℝ} (hm : 0 < m) (hr : 0 < r)
    (ht : 0 < t) (hk : 0 < k)
    (low : n*t / m < k*t / r) (high : k*t / r < (n+1)*t / m) :
    r*n/k < m ∧ m < r*(n+1)/k := by
  have h₁ : t*(r*n) < t*(m*k) := by nlinarith [(div_lt_div_iff₀ hm hr).mp low]
  have h₂ : t*(m*k) < t*(r*(n+1)) := by nlinarith [(div_lt_div_iff₀ hr hm).mp high]
  exact ⟨(div_lt_iff₀ hk).mpr (lt_of_mul_lt_mul_left h₁ ht.le),
    (lt_div_iff₀ hk).mpr (lt_of_mul_lt_mul_left h₂ ht.le)⟩

/-- Bends of different sizes can be tested on one recorded path. Every selected
encounter must separately satisfy the elastic balance in the same rest frame. -/
theorem mixed_shift (x t : ℕ → ℝ) (m : ℝ)
    (step : ∀ j, x (j+1) = x j + t j / m) (n : ℕ) :
    x n = x 0 + (∑ j ∈ Finset.range n, t j) / m := by
  induction n with
  | zero => simp
  | succ n ih => rw [step n, ih, Finset.sum_range_succ, add_div]; ring

/-- Less accumulated softening puts the test mass above the mounted threshold.
More softening puts it below. The reference angle and both masses are positive. -/
theorem threshold_sides {m e a b : ℝ} (hm : 0 < m) (he : 0 < e) (hb : 0 < b) :
    (a/m < b/e ↔ e*a/b < m) ∧ (b/e < a/m ↔ m < e*a/b) := by
  constructor
  · rw [div_lt_div_iff₀ hm he, div_lt_iff₀ hb]
    constructor <;> intro h <;> nlinarith
  · rw [div_lt_div_iff₀ he hm, lt_div_iff₀ hb]
    constructor <;> intro h <;> nlinarith

end OPH.RecoilComparator
