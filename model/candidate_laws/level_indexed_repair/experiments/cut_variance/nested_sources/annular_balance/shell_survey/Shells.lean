import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Shell volumes at matched area boundaries for the first-order annular
comparison. The identification of the readings is a physical hypothesis. -/
namespace OPH.ArealShellSurvey

noncomputable def u (a b c : ℝ) := a*(c^2-b^2)/(b*(c^2-a^2))
noncomputable def v (a b c : ℝ) := c*(b^2-a^2)/(b*(c^2-a^2))
noncomputable def peak (a b c : ℝ) := (b^2-a^2)*(c^2-b^2)/(2*b*(c^2-a^2))

private theorem gap {a b : ℝ} (ha : 0 < a) (hab : a < b) : 0 < b^2-a^2 := by
  nlinarith only [mul_pos (sub_pos.mpr hab) (show 0 < b+a by linarith)]

/-- H is the unknown change of core volume. I and O are the two shell
volume changes at fixed areal markers. H cancels even when nonzero. -/
theorem two_shells (a b c H I O : ℝ) (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    2*(H+I)/b - u a b c * (2*H/a) - v a b c * (2*(H+I+O)/c) =
      4*peak a b c*(I/(b^2-a^2) - O/(c^2-b^2)) := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have gab := gap ha hab
  have gbc := gap hb hbc
  have gac := gap ha (hab.trans hbc)
  unfold u v peak
  field_simp [ha.ne', hb.ne', hc.ne', gab.ne', gbc.ne', gac.ne']
  ring

/-- An individual shell volume removes the swept boundary volumes on the
round reference. H is the unknown change of volume inside the inner marker. -/
theorem single_band_moving (a b H I da db : ℝ) (ha : 0 < a) (hab : a < b) :
    (b*(-db+2*(H+I)/b)-a*(-da+2*H/a))/2 = I-b*db/2+a*da/2 := by
  field_simp [ha.ne', (ha.trans hab).ne']
  ring

/-- For slopes (0,h,0), the middle residual and even the middle conversion
cancel from the sum of swept-volume-corrected shell readings. -/
theorem spike_sum (a b c h ea eb ec ηa ηb ηc Jab Jbc : ℝ)
    (inner : 2*Jab = b*((h-eb)/ηb)+a*(ea/ηa))
    (outer : 2*Jbc = -c*(ec/ηc)-b*((h-eb)/ηb)) :
    Jab+Jbc = (a*(ea/ηa)-c*(ec/ηc))/2 := by
  linear_combination inner/2 + outer/2

/-- Equal responses q miss at least half the required contrast when both
backgrounds share the same calibration and entropy error bound. -/
theorem tied_instrument (gain q h w e5 e7 radius : ℝ)
    (five : gain*q = -w*h-e5) (seven : gain*q = h-e7)
    (lo : -radius ≤ e5) (hi : e7 ≤ radius) :
    (1+w)*h ≤ 2*radius := by
  nlinarith [five, seven]

/-- Measured area changes da, db, dc let the registered markers move.
Subtract their reference swept volumes at the two faces of each shell. -/
theorem moving_boundaries (a b c H I O da db dc : ℝ) (ha : 0 < a)
    (hab : a < b) (hbc : b < c) :
    (-db+2*(H+I)/b) - u a b c*(-da+2*H/a) - v a b c*(-dc+2*(H+I+O)/c) =
      4*peak a b c*((I - b*db/2 + a*da/2)/(b^2-a^2)
                   - (O - c*dc/2 + b*db/2)/(c^2-b^2)) := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have gab := gap ha hab
  have gbc := gap hb hbc
  have gac := gap ha (hab.trans hbc)
  unfold u v peak
  field_simp [ha.ne', hb.ne', hc.ne', gab.ne', gbc.ne', gac.ne']
  ring

/-- x,y calibrate first and repeat receipts in the inner shell; z,w in
the outer shell. Independent positive gains absorb both area gaps. The
observed second-flight deficits force the same inequality for all gains. -/
theorem census_sign (x y z w : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hw : 0 ≤ w) :
    5*(-11*x-11*y+9*z+12*w) ≤ 3*(-15*x-16*y+15*z+24*w) := by
  linarith

/-- Minimum common error of the two entropy contrasts if a positive
multiple of these census readings is used as the physical response. -/
theorem census_error (s5 s7 v h e5 e7 m : ℝ) (comp : 5*s7 ≤ 3*s5)
    (five : s5 = -v*h-e5) (seven : s7 = h-e7)
    (lo : -m ≤ e5) (hi : e7 ≤ m) : (5+3*v)*h ≤ 8*m := by
  nlinarith

assert_no_sorry census_sign
assert_no_sorry census_error
assert_no_sorry single_band_moving
assert_no_sorry spike_sum
assert_no_sorry moving_boundaries
assert_no_sorry two_shells
assert_no_sorry tied_instrument
end OPH.ArealShellSurvey
