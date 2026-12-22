import Mathlib

namespace OPH.NativeRegionalWork

/-- A decreasing weight is built from nested ball indicators and a constant. -/
theorem layer_cake (w : ℕ → ℝ) (d D : ℕ) (hd : d ≤ D) :
    w d = w D + ∑ k ∈ Finset.range D, (if d ≤ k then w k - w (k+1) else 0) := by
  induction D with
  | zero =>
    have : d = 0 := by omega
    subst d
    simp
  | succ D ih =>
    rw [Finset.sum_range_succ]
    by_cases h : d ≤ D
    · rw [if_pos h]
      linarith [ih h]
    · have : d = D + 1 := by omega
      subst d
      rw [if_neg (by omega)]
      have hz : (∑ k ∈ Finset.range D,
          (if D + 1 ≤ k then w k - w (k+1) else 0)) = 0 := by
        apply Finset.sum_eq_zero
        intro i hi
        have := Finset.mem_range.mp hi
        rw [if_neg (by omega)]
      rw [hz]
      ring

theorem nonnegative_step (w : ℕ → ℝ) (hw : Antitone w) (k : ℕ) :
    0 ≤ w k - w (k+1) := sub_nonneg.mpr (hw (by omega))

theorem diamond_decreases (r d e : ℝ) (hr : 0 < r) (hd : 0 ≤ d) (hde : d ≤ e) :
    max 0 (r - e^2/r) ≤ max 0 (r - d^2/r) := by
  have hs : d^2 ≤ e^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hde) (show 0 ≤ e + d by linarith)]
  exact max_le_max (le_refl 0) (sub_le_sub_left (div_le_div_of_nonneg_right hs hr.le) r)

/-- A contrast with nonpositive ball and volume readings separates every
nonnegative mixture from a strictly positive entropy contrast. The signs of
the two common gains are taken into the measured contrasts first. -/
theorem separated_contrast {ι : Type*} [Fintype ι] (a b : ι → ℝ) (gain vol obs : ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, b i ≤ 0)
    (hg : 0 ≤ gain) (hv : vol ≤ 0) (hy : 0 < obs) :
    obs ≠ (∑ i, a i * b i) + gain * vol := by
  have hs : (∑ i, a i * b i) ≤ 0 :=
    Finset.sum_nonpos fun i _ => mul_nonpos_of_nonneg_of_nonpos (ha i) (hb i)
  linarith [mul_nonpos_of_nonneg_of_nonpos hg hv]

#print axioms layer_cake
#print axioms nonnegative_step
#print axioms diamond_decreases
#print axioms separated_contrast

end OPH.NativeRegionalWork
