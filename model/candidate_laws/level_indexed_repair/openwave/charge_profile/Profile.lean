import Mathlib

/-! Signed inclusive charge responses of a finite radial preparation. -/
namespace OPH.ChargeProfile

/-- The observable with shell charges c(j+1)-c(j) is a weighted combination of
enclosed charges. No spatial field or interpolation between bins is required. -/
theorem summation_by_parts (w c : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ Finset.range n, w j * (c (j+1) - c j) =
      w n*c n - w 0*c 0 + ∑ j ∈ Finset.range n, (w j - w (j+1))*c (j+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ, ih]
    ring

/-- A positive inner reading on a neutral finite response forces some
positive enclosed charge whenever its calibrated weights decrease with radius. -/
theorem positive_cut (n : ℕ) (w c : ℕ → ℝ) (start : c 0 = 0) (neutral : c n = 0)
    (decreasing : ∀ j < n, w (j+1) ≤ w j)
    (signal : 0 < ∑ j ∈ Finset.range n, w j * (c (j+1)-c j)) :
    ∃ j < n, 0 < c (j+1) := by
  by_contra! hn
  rw [summation_by_parts, start, neutral] at signal
  simp only [mul_zero, sub_zero, zero_add] at signal
  have hsum : (∑ j ∈ Finset.range n, (w j-w (j+1))*c (j+1)) ≤ 0 :=
    Finset.sum_nonpos (fun j hj => mul_nonpos_of_nonneg_of_nonpos
      (sub_nonneg.mpr (decreasing j (Finset.mem_range.mp hj)))
      (hn j (Finset.mem_range.mp hj)))
  linarith

/-- The same certificate works with radii squared: a negative second moment
under neutral total response forces some finite positive enclosed reading. -/
theorem negative_moment (n : ℕ) (r c : ℕ → ℝ) (h0 : c 0 = 0) (hn : c n = 0)
    (hr : ∀ j < n, r j ≤ r (j+1))
    (hm : (∑ j ∈ Finset.range n, r j*(c (j+1)-c j)) < 0) :
    ∃ j < n, 0 < c (j+1) := by
  apply positive_cut n (fun j => -r j) c h0 hn
  · intro j hj
    exact neg_le_neg (hr j hj)
  · simp only [neg_mul, Finset.sum_neg_distrib]
    linarith

/-- Independent bounds on two physical signed probes establish the sign of
their difference, with no fit of charge magnitudes on a radial grid. -/
theorem resolved_shell {i o a b : ℝ} (hi : a ≤ i) (ho : o ≤ b)
    (pos : 0 < a) (gap : b < a) : 0 < i ∧ o-i < 0 :=
  ⟨lt_of_lt_of_le pos hi, by linarith⟩

/-- With the same finite menu of momentum settings on two bands, K is the
positive weighted mean squared transfer of the higher band. Halving every
momentum divides that mean by four. The error is in the independently
calibrated slope, not an assumption on the sign of either window. -/
theorem two_band_guard {slope err K inner outer : ℝ} (hk : 0 < K)
    (herr : 0 ≤ err) (margin : 5 * err < 3 * slope)
    (hi : (slope - err) * K ≤ inner) (ho : outer ≤ (slope + err) * K / 4) :
    0 < inner ∧ outer - inner < 0 := by
  have hp : 0 < (slope - err) * K := mul_pos (by linarith) hk
  have hgap : 0 < (3 * slope - 5 * err) * K := mul_pos (by linarith) hk
  constructor <;> nlinarith

/-- In one observer's calibrated energy and momentum units, an isolated
parent with a massive daughter and additional future causal output is
strictly heavier than the daughter. E and p are daughter energy and
momentum magnitude, k is the other output's positive energy, d is the
spatial dot product, and h is the other output's invariant square. -/
theorem decay_order {parent daughter E p k d h : ℝ} (hd : 0 ≤ daughter)
    (hn : 0 ≤ parent) (massive : p < E) (released : 0 < k)
    (dot_bound : d ≤ p * k) (causal : 0 ≤ h)
    (closure : parent^2 = daughter^2 + 2 * (E * k - d) + h) :
    daughter < parent := by
  have hpositive := mul_lt_mul_of_pos_right massive released
  by_contra! he
  have hs := mul_nonneg (sub_nonneg.mpr he) (show 0 ≤ daughter + parent by linarith)
  nlinarith

end OPH.ChargeProfile
