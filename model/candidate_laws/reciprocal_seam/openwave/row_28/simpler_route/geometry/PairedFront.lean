import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

namespace OPH.PairedFront

/-- The comparison uses proper lengths of the same angular sector on two opposite
    null fronts. A common unit gain, angular aperture and elapsed factor cancel.
    The signed null drift law is a premise on the stated effective branch. -/
theorem ratio_cancels_calibration
    (H R c k F : ℝ) (hc : c ≠ 0) (hk : k ≠ 0) (hF : F ≠ 0) :
    (k * ((H * R + c) * F) + k * ((H * R - c) * F)) /
      (k * ((H * R + c) * F) - k * ((H * R - c) * F)) = H * R / c := by
  have hn : k * ((H * R + c) * F) + k * ((H * R - c) * F) = 2*k*F*H*R := by ring
  have hd : k * ((H * R + c) * F) - k * ((H * R - c) * F) = 2*k*F*c := by ring
  rw [hn, hd]
  field_simp [hc, hk, hF]

/-- No absolute elapsed unit or arc-unit gain is needed to decide the ideal null
    horizon equality. Same endpoints and a nondegenerate comparison are required. -/
theorem unit_ratio_iff_screen_tangent
    (H R c ratio : ℝ) (hc : c ≠ 0) (h : ratio = H * R / c) :
    ratio = 1 ↔ H * R = c := by
  rw [h, div_eq_iff hc, one_mul]

/-- With an independently calibrated symmetric screen and vacuum relation, the
    scale-free departure from one gives the squared correction to the usual
    fixed-area curvature prediction. -/
theorem curvature_area_product
    (H R c area curvature ratio : ℝ)
    (ha : area = 4 * Real.pi * R ^ 2)
    (hLambda : curvature = 3 * (H / c) ^ 2)
    (hratio : ratio = H * R / c) :
    curvature * area = 12 * Real.pi * ratio ^ 2 := by
  rw [ha, hLambda, hratio]
  ring

/-- Interior comparison on an arbitrary flat FLRW branch. The outward and
    inward radius changes differ by an equal-sign optical integral. Their
    average cancels that integral without measuring an absolute spatial unit. -/
theorem interior_growth_from_arcs
    (g R D k : ℝ) (hR : R ≠ 0) (hk : k ≠ 0) :
    (k * (g * R + D) + k * (g * R - D)) / (2 * (k * R)) = g := by
  field_simp [hR, hk]
  ring

end OPH.PairedFront
