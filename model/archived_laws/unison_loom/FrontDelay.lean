import Std

/-! Six calibrated delays. See FRONT_DELAY.md for the rank bound and
the application to the first possible response in a Loom loop. -/
namespace Loom.FrontDelay
open Lean.Grind

variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- Orient a nonzero left null vector so its largest component in
magnitude is positive, then divide by that component. A column error
bounded by d contributes at most d after multiplication. -/
theorem weighted (x w d : K) (lo : -d ≤ x) (hi : x ≤ d)
    (wl : -1 ≤ w) (wh : w ≤ 1) : w*x ≤ d := by
  by_cases hw : 0 < w
  · have h₁ := OrderedRing.mul_nonneg (show 0 ≤ w by grind) (show 0 ≤ d-x by grind)
    have h₂ := OrderedRing.mul_nonneg (show 0 ≤ 1-w by grind) (show 0 ≤ d by grind)
    grind
  · have h₁ := OrderedRing.mul_nonneg (show 0 ≤ -w by grind) (show 0 ≤ d+x by grind)
    have h₂ := OrderedRing.mul_nonneg (show 0 ≤ 1+w by grind) (show 0 ≤ d by grind)
    grind

/-- Order the maximum component first. The column of I minus the
normalized prediction must have weighted sum one. -/
theorem six (a b c d e f v w x y z r : K)
    (null : (1-a) + v*(-b) + w*(-c) + x*(-d) + y*(-e) + z*(-f) = 0)
    (ha : a ≤ r)
    (hb : -r ≤ b ∧ b ≤ r) (hc : -r ≤ c ∧ c ≤ r) (hd : -r ≤ d ∧ d ≤ r)
    (he : -r ≤ e ∧ e ≤ r) (hf : -r ≤ f ∧ f ≤ r)
    (hv : -1 ≤ v ∧ v ≤ 1) (hw : -1 ≤ w ∧ w ≤ 1) (hx : -1 ≤ x ∧ x ≤ 1)
    (hy : -1 ≤ y ∧ y ≤ 1) (hz : -1 ≤ z ∧ z ≤ 1) : 1 ≤ 6*r := by
  have h₁ := weighted b v r hb.1 hb.2 hv.1 hv.2
  have h₂ := weighted c w r hc.1 hc.2 hw.1 hw.2
  have h₃ := weighted d x r hd.1 hd.2 hx.1 hx.2
  have h₄ := weighted e y r he.1 he.2 hy.1 hy.2
  have h₅ := weighted f z r hf.1 hf.2 hz.1 hz.2
  grind

end Loom.FrontDelay
