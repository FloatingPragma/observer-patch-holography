import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite consequences of the two disjoint launch windows.
The metric, calibration, angle enclosures and smooth identities enter as hypotheses.
This file does not posit any field equation or infer a matter source. -/

namespace UnisonLatch.LightBudget

theorem split {b s c early late : ℝ}
    (arrived : b ≤ early) (returned : s ≤ late) (absent : early + late < c) :
    b + s < c := by linarith

theorem no_subadditive {b s c early late : ℝ}
    (arrived : b ≤ early) (returned : s ≤ late) (absent : early + late < c)
    (sub : c ≤ b + s) : False :=
  (not_lt.mpr sub) (split arrived returned absent)

-- In a positive space form write b,s,c for the sines of the half angles.
-- The excluded region r ≤ .9735 would require both cosines to be large.
theorem latitude {b s c r x y : ℝ}
    (hb : 0.8090169 ≤ b) (hs : 0.3090169 ≤ s) (hc : c ≤ 0.9619385)
    (xb : 0 ≤ x) (ys : 0 ≤ y)
    (xr : r ≤ 0.9735 → 0.61621^2 ≤ x^2)
    (yr : r ≤ 0.9735 → 0.95367^2 ≤ y^2)
    (angle : b*y + s*x < c) : 0.9735 < r := by
  by_contra! hr
  have hx : 0.61621 ≤ x := by nlinarith [xr hr]
  have hy : 0.95367 ≤ y := by nlinarith [yr hr]
  nlinarith [mul_le_mul_of_nonneg_right hb ys, mul_le_mul_of_nonneg_right hs xb]

theorem cosine_bound {r a x m k : ℝ} (hr : 0 ≤ r) (hu : r ≤ 0.9735)
    (ha : 0 ≤ a) (ham : a ≤ m) (hx : x^2 = 1 - (r*a)^2)
    (hk : k^2 ≤ 1 - (0.9735*m)^2) : k^2 ≤ x^2 := by
  have h : r*a ≤ 0.9735*m := mul_le_mul hu ham ha (by norm_num)
  have h0 : 0 ≤ r*a := mul_nonneg hr ha
  nlinarith [mul_self_le_mul_self h0 h]

-- G is the mean comoving Einstein component in clock units, q the integrated
-- optical budget over the four unit intervals. The last hypothesis follows
-- from the FLRW identity and the integral Cauchy inequality in that chart.
theorem mean_bound {b s q G : ℝ} (hb : 1.813 < b) (hs : 0.611 < s)
    (h : b+s ≤ q) (variance : 3*q^2 ≤ 16*G) :
    1.101708 < G := by
  have hp : 2.424 < q := by linarith
  nlinarith [mul_pos (sub_pos.mpr hp) (show 0 < q + 2.424 by linarith)]

-- Milne: T = age * k. Even the earlier gain launches two periods after
-- the opening, so a trip completed by k=4 takes at most two periods.
theorem no_inertial {age ks kc : ℝ}
    (ha : 0 < age) (far : 4 < age*kc)
    (ratio : 0.103 < ks/kc) (positive : 0 < kc)
    (short : 0.837 < ks) (seen : (age+2)*ks ≤ 2) : False := by
  have r := (lt_div_iff₀ positive).mp ratio
  nlinarith [mul_lt_mul_of_pos_left r ha]

assert_no_sorry split
assert_no_sorry no_subadditive
assert_no_sorry latitude
assert_no_sorry cosine_bound
assert_no_sorry mean_bound
assert_no_sorry no_inertial
end UnisonLatch.LightBudget
