import Mathlib.Tactic

namespace OPH.MamenasVisser.ObserverComparisons

/-- Multiplying by the same activity for each marked stock cancels from
the four-read probability ratio, including the normalization. -/
theorem loading_odds (a z u v w x : ℝ) (ha : a ≠ 0) (hz : z ≠ 0)
    (hv : v ≠ 0) (hw : w ≠ 0) :
    ((u / z) * (a^2*x / z)) / ((a*v / z) * (a*w / z)) = u*x/(v*w) := by
  field_simp

/-- Sorting a calibrated rung into a weight can distinguish preparations
even when every trial accounts for the same initial energy. -/
theorem residual_offsets_weight (coldA weightA coldB weightB : ℝ)
    (h : coldA + weightA = coldB + weightB) :
    weightA - weightB = coldB - coldA := by linarith

/-- On the transported pair the four reduced readings are the means of
the raised rung and the spent sign rungs in the coherent and copied arms.
Their difference survives dumping whenever a weight rung exceeds a sign rung. -/
theorem transported_dump_payout (weightGap signGap : ℝ) :
    ((3/8 : ℝ)*weightGap - (7/8 : ℝ)*signGap) -
      ((1/4 : ℝ)*weightGap - (3/4 : ℝ)*signGap) = (weightGap-signGap)/8 := by
  ring

/-- If material length is proportional to the inverse excursion-hit
probability, common calibration with the echo requires equal products. -/
theorem range_scale (a b p q s : ℝ) (hp : p ≠ 0) (hq : q ≠ 0)
    (ha : a = s / p) (hb : b = s / q) : a*p = b*q := by
  rw [ha, hb]
  field_simp

/-- Reversing or redefining the signed flux cannot cure disagreement of
the sums measured on the two sides of a closed boundary. -/
theorem continuity_requires_balance (l₀ l₁ r₀ r₁ j : ℝ)
    (hl : l₀ - l₁ = j) (hr : r₁ - r₀ = j) :
    l₀ + r₀ = l₁ + r₁ := by linarith

end OPH.MamenasVisser.ObserverComparisons
