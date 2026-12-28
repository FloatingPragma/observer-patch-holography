import Mathlib.Tactic

/-! Finite recoil-energy comparisons at matched initial energy and momentum. -/
namespace CounterforceCurvature

/-- A transverse component gives a lower bound on the excess over the
    longitudinal affine prediction, even when the outgoing energy is zero. -/
private theorem oneSign (E x v a : ℝ) (hE : 0 < E) (hx : 0 ≤ x)
    (hv : |v| ≤ 1) (ha : 0 ≤ a)
    (hshell : a ^ 2 = E ^ 2 + 2 * E * v * x + x ^ 2) :
    x ^ 2 * (1 - v ^ 2) ≤ 2 * (E + x) * (a - (E + v * x)) := by
  obtain ⟨hlo, hhi⟩ := abs_le.mp hv
  have hperp : 0 ≤ 1 - v ^ 2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hhi) (show 0 ≤ 1 + v by linarith)]
  have hres : 0 ≤ x ^ 2 * (1 - v ^ 2) := mul_nonneg (sq_nonneg x) hperp
  have hfactor : (a - (E + v * x)) * (a + (E + v * x)) = x ^ 2 * (1 - v ^ 2) := by
    nlinarith
  have hsmall : 0 ≤ a - (E + v * x) := by
    by_contra! h
    have hpos : 0 < a + (E + v * x) := by linarith
    have := mul_neg_of_neg_of_pos h hpos
    linarith
  have htop : a ≤ E + x := by
    by_contra! h
    have hpos : 0 < (a - (E + x)) * (a + (E + x)) :=
      mul_pos (sub_pos.mpr h) (by linarith)
    nlinarith [mul_nonneg (mul_nonneg hE.le hx) (sub_nonneg.mpr hhi)]
  have hlarge : a + (E + v * x) ≤ 2 * (E + x) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hhi) hx]
  calc
    x ^ 2 * (1 - v ^ 2) = (a - (E + v * x)) * (a + (E + v * x)) := hfactor.symm
    _ ≤ (a - (E + v * x)) * (2 * (E + x)) := mul_le_mul_of_nonneg_left hlarge hsmall
    _ = _ := mul_comm _ _

/-- The observable is the symmetric average of the two outgoing energies
    minus the energy before the pair of opposite probe settings. -/
noncomputable def excess (E a b : ℝ) : ℝ := (a + b) / 2 - E

theorem oneAxis (E x v a b : ℝ) (hE : 0 < E) (hx : 0 ≤ x)
    (hv : |v| ≤ 1) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hplus : a ^ 2 = E ^ 2 + 2 * E * v * x + x ^ 2)
    (hminus : b ^ 2 = E ^ 2 - 2 * E * v * x + x ^ 2) :
    x ^ 2 * (1 - v ^ 2) ≤ 2 * (E + x) * excess E a b := by
  have upper := oneSign E x v a hE hx hv ha hplus
  have lower := oneSign E x (-v) b hE hx (by simpa using hv) hb (by nlinarith)
  unfold excess
  nlinarith

/-- Combine two independently resolved symmetric excesses on the same
    preparation. The projection inequality is the geometry premise. -/
theorem twoAxes (E x v w S T c : ℝ)
    (hv : x ^ 2 * (1 - v ^ 2) ≤ 2 * (E + x) * S)
    (hw : x ^ 2 * (1 - w ^ 2) ≤ 2 * (E + x) * T)
    (hproj : v ^ 2 + w ^ 2 ≤ 1 + c) :
    (1 - c) * x ^ 2 ≤ 2 * (E + x) * (S + T) := by
  nlinarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hproj)]

theorem zeroRecoil (E x S T c : ℝ) (hc : c < 1)
    (h : (1 - c) * x ^ 2 ≤ 2 * (E + x) * (S + T)) (hzero : S + T = 0) : x = 0 := by
  rw [hzero, mul_zero] at h
  by_contra hn
  exact (not_lt_of_ge h) (mul_pos (sub_pos.mpr hc) (sq_pos_of_ne_zero hn))

/-- A recoil of at least r forces a minimum sum of the measured excesses.
    This pointwise threshold can be averaged at a common initial energy. -/
theorem aboveThreshold (E x r S T c : ℝ) (hE : 0 < E) (hr : 0 ≤ r)
    (hrx : r ≤ x) (hc : c ≤ 1)
    (h : (1 - c) * x ^ 2 ≤ 2 * (E + x) * (S + T)) :
    (1 - c) * r ^ 2 / (2 * (E + r)) ≤ S + T := by
  have hx := hr.trans hrx
  have hmono : r ^ 2 * (E + x) ≤ x ^ 2 * (E + r) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hrx)
      (add_nonneg (mul_nonneg hE.le (add_nonneg hx hr)) (mul_nonneg hr hx))]
  have hscaled := mul_le_mul_of_nonneg_left hmono (sub_nonneg.mpr hc)
  have hresult := mul_le_mul_of_nonneg_right h (show 0 ≤ E + r by linarith)
  apply (div_le_iff₀ (show 0 < 2 * (E + r) by linarith)).2
  by_contra! hbad
  have := mul_pos (sub_pos.mpr hbad) (show 0 < E + x by linarith)
  nlinarith

/-- A signed probe and its matched scalar reference cancel the common
    background and give the neutral-current alignment equation. -/
theorem one_probe_selects_em (M I r t g a gY b : ℝ) (hI : I ≠ 0) (ht : t ≠ 0)
    (signed : M + I * (r + t * (g*a - gY*b)) = 0)
    (reference : M + I*r = 0) : g*a = gY*b := by
  have hz : (I*t) * (g*a - gY*b) = 0 := by linear_combination signed - reference
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left (mul_ne_zero hI ht))

end CounterforceCurvature
