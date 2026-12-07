import Mathlib

namespace OPH.ReciprocalSeam.StrainRuler

/-- A positive continuation agreeing whenever a finite-data mask vanishes.
For finitely many nonzero samples t one may take p(s) = ∏ (1 - s/t). -/
noncomputable def continuation (a : ℝ) (p : ℝ → ℝ) (s : ℝ) : ℝ :=
  (1 + a * (s * p s) / 2)^2 + (s * p s)^2

theorem positive (a : ℝ) (p : ℝ → ℝ) (s : ℝ) :
    0 < continuation a p s := by
  unfold continuation
  by_cases h : s * p s = 0
  · rw [h]; norm_num
  · nlinarith [sq_pos_of_ne_zero h, sq_nonneg (1 + a * (s*p s)/2)]

theorem observed (a : ℝ) (p : ℝ → ℝ) (s : ℝ) (h : s * p s = 0) :
    continuation a p s = 1 := by simp [continuation, h]

theorem arbitrary_tangent (a dp : ℝ) (p : ℝ → ℝ) (hp : HasDerivAt p dp 0)
    (normal : p 0 = 1) : HasDerivAt (continuation a p) a 0 := by
  have ht : HasDerivAt (fun s : ℝ => s * p s) 1 0 := by
    simpa [normal] using (hasDerivAt_id (0:ℝ)).mul hp
  have hA := ((hasDerivAt_const (0:ℝ) (1:ℝ)).add
      (((hasDerivAt_const (0:ℝ) a).mul ht).div_const 2)).pow 2
  have htot := hA.add (ht.pow 2)
  convert htot using 1
  simp
  ring

/-- Each measured gap can have error epsilon. A qualified quadratic
remainder of size K h²/2 at both strain offsets bounds the central estimate. -/
theorem measured_secant (h K ε j x₀ xp xm rp rm : ℝ) (step : 0<h)
    (bPlus : |xp - x₀ - j*h| ≤ K*h^2/2)
    (bMinus : |xm - x₀ + j*h| ≤ K*h^2/2)
    (ePlus : |rp-xp| ≤ ε) (eMinus : |rm-xm| ≤ ε) :
    |(rp-rm)/(2*h) - j| ≤ K*h/2 + ε/h := by
  rw [abs_le] at *
  constructor
  · field_simp [ne_of_gt step]
    nlinarith [bPlus.1, bMinus.2, ePlus.1, eMinus.2]
  · field_simp [ne_of_gt step]
    nlinarith [bPlus.2, bMinus.1, ePlus.2, eMinus.1]

end OPH.ReciprocalSeam.StrainRuler
