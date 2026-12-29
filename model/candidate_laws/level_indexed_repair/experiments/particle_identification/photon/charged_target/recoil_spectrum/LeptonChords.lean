import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A detector premise assigns the three measured contrasts to squared chords
of three bearings in one frame, with the indicated positive reduced masses.
Only the metric triangle inequality is needed after this premise is known. -/

namespace LeptonChords

/-- First convert an offset-free reciprocal-energy contrast to the squared
distance between the two outward unit bearings in the common rest frame. -/
theorem calibrated_chord {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (u v : V) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    {x y D : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hD : D = (1 - inner ℝ u v) * (1 / x + 1 / y)) :
    dist u v ^ 2 = 2 * (x * y / (x + y)) * D := by
  rw [dist_eq_norm, norm_sub_sq_real, hu, hv, hD]
  field_simp [hx.ne', hy.ne', (add_pos hx hy).ne']
  ring

private theorem chord_bound {d μ D B : ℝ} (hμ : 0 < μ) (hB : 0 ≤ B)
    (h : d ^ 2 = 2 * μ * D) (hDB : D ≤ B) :
    d ≤ Real.sqrt μ * Real.sqrt (2 * B) := by
  have hsq : d ^ 2 ≤ (Real.sqrt μ * Real.sqrt (2 * B)) ^ 2 := by
    rw [h, mul_pow, Real.sq_sqrt hμ.le, Real.sq_sqrt (by positivity : 0 ≤ 2 * B)]
    nlinarith only [mul_le_mul_of_nonneg_left hDB hμ.le]
  exact le_of_sq_le_sq hsq (by positivity)

/-- The heavy-pair contrast relative to the larger electron contrast. Taking
the metric to be Euclidean distance of outward unit bearings gives CHORDS.md. -/
theorem common_bearing_ceiling {X : Type*} [PseudoMetricSpace X] (e m t : X)
    {μem μet μmt Dem Det Dmt : ℝ} (hem : 0 < μem) (het : 0 < μet) (hmt : 0 < μmt)
    (pem : dist m e ^ 2 = 2 * μem * Dem) (pet : dist e t ^ 2 = 2 * μet * Det)
    (pmt : dist m t ^ 2 = 2 * μmt * Dmt) :
    Dmt ≤ ((Real.sqrt μem + Real.sqrt μet) ^ 2 / μmt) * max Dem Det := by
  let B := max Dem Det
  have hd : 0 ≤ Dem := nonneg_of_mul_nonneg_right
    (pem ▸ sq_nonneg (dist m e)) (by positivity : 0 < 2 * μem)
  have hB : 0 ≤ B := hd.trans (le_max_left _ _)
  have htri : dist m t ≤ (Real.sqrt μem + Real.sqrt μet) * Real.sqrt (2 * B) := by
    rw [add_mul]
    exact (dist_triangle m e t).trans (add_le_add
      (chord_bound hem hB pem (le_max_left _ _))
      (chord_bound het hB pet (le_max_right _ _)))
  have hs := pow_le_pow_left₀ (dist_nonneg : 0 ≤ dist m t) htri 2
  rw [pmt, mul_pow, Real.sq_sqrt (by positivity : 0 ≤ 2 * B)] at hs
  change Dmt ≤ _ / μmt * B
  rw [div_mul_eq_mul_div, le_div_iff₀ hmt]
  linarith only [hs]

/-- The nominal price matrix has unit diagonal and zero off-diagonal.
Label the electron 0 and choose 1 to give the larger electron contrast.
The shared diagonal K₁₁ has coefficient 1−ρ; all offsets are already removed. -/
theorem shared_diagonal_error (K : Fin 3 → Fin 3 → ℝ) {ρ ε : ℝ}
    (hρ : 0 ≤ ρ) (hρ1 : ρ ≤ 1)
    (hK : ∀ i j, |K i j - (if i = j then 1 else 0)| ≤ ε)
    (hfit : K 1 1 + K 2 2 - K 1 2 - K 2 1 ≤
      ρ * (K 0 0 + K 1 1 - K 0 1 - K 1 0)) :
    (1 - ρ) / (2 + ρ) ≤ ε := by
  have hdiag (i : Fin 3) : |K i i - 1| ≤ ε := by simpa using hK i i
  have hoff (i j : Fin 3) (h : i ≠ j) : |K i j| ≤ ε := by simpa [h] using hK i j
  have shared : 1 - ε ≤ K 1 1 := by linarith only [(abs_le.mp (hdiag 1)).1]
  have scaled := mul_le_mul_of_nonneg_left shared (sub_nonneg.mpr hρ1)
  have dee : K 0 0 ≤ 1 + ε := by linarith only [(abs_le.mp (hdiag 0)).2]
  have e0 := mul_le_mul_of_nonneg_left dee hρ
  have e1 := mul_le_mul_of_nonneg_left ((abs_le.mp (hoff 0 1 (by decide))).1) hρ
  have e2 := mul_le_mul_of_nonneg_left ((abs_le.mp (hoff 1 0 (by decide))).1) hρ
  apply (div_le_iff₀ (by linarith : 0 < 2 + ρ)).mpr
  linarith only [scaled, e0, e1, e2, hfit, (abs_le.mp (hdiag 2)).1,
    (abs_le.mp (hoff 1 2 (by decide))).2, (abs_le.mp (hoff 2 1 (by decide))).2]

end LeptonChords
