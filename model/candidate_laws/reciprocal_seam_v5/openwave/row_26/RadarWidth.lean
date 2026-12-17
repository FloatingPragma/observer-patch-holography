import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparison of two transverse readings at matched radar events.
    The displayed transcript is N₀ D_A with r₀ = 1 and E normalized in t.
    Its formula and a common gain across stations are inputs.
    The two models retain the same time–radial metric. -/
namespace V5World.RadarWidth
noncomputable section

def radius (R : ℝ) := 3*R/4 + 1/(4*R)
def original (R : ℝ) := radius R - 1
def warped (R : ℝ) := R * (3/4*(1-1/R) - 1/12*(1-1/R^3))

theorem sameLapse (R : ℝ) (h : 1 < R) :
    1 - radius R / 25 = 1 - 3*R/100 - 1/(100*R) := by
  have hR : 0 < R := by linarith
  unfold radius
  field_simp
  ring

theorem gap (R : ℝ) (h : 1 < R) :
    original R - warped R = (R-1)^3 / (12*R^2) := by
  have hR : 0 < R := by linarith
  unfold original warped radius
  field_simp
  ring

theorem widths (R : ℝ) (h : 1 < R) :
    0 < warped R ∧ warped R < original R := by
  have hR : 0 < R := by linarith
  have hd := sub_pos.mpr h
  constructor
  · have hw : warped R =
        (R-1) * (8*(R-1)^2 + 15*(R-1) + 6) / (12*R^2) := by
      unfold warped
      field_simp
      ring
    rw [hw]
    positivity
  · apply sub_pos.mp
    rw [gap R h]
    positivity

private theorem ratio (R : ℝ) (h : 1 < R) :
    warped R / original R = 1 - (R-1)^2 / (3*R*(3*R-1)) := by
  have hR : 0 < R := by linarith
  have ht : 0 < 3*R-1 := by linarith
  obtain ⟨hw, ho⟩ := widths R h
  apply (div_eq_iff (hw.trans ho).ne').mpr
  have he : (R-1)^3 / (12*R^2) = (R-1)^2 / (3*R*(3*R-1)) * original R := by
    rw [div_mul_eq_mul_div]
    have hu : 0 < 12*R^2 := by positivity
    have hv : 0 < 3*R*(3*R-1) := mul_pos (by positivity) ht
    apply (div_eq_div_iff hu.ne' hv.ne').mpr
    unfold original radius
    field_simp
    ring
  rw [sub_mul, one_mul, ← he]
  linarith only [gap R h]

/-- Strict ordering of the ratios distinguishes the models even when
    a constant gain has been fitted at the first station. -/
theorem ratioDecreases {x y : ℝ} (hx : 1 < x) (hxy : x < y) :
    warped y / original y < warped x / original x := by
  have hy := hx.trans hxy
  have hx' : 0 < 3*x*(3*x-1) := mul_pos (by linarith) (by linarith)
  have hy' : 0 < 3*y*(3*y-1) := mul_pos (by linarith) (by linarith)
  rw [ratio y hy, ratio x hx, sub_lt_sub_iff_left, div_lt_div_iff₀ hx' hy']
  apply sub_pos.mp
  rw [show (y-1)^2 * (3*x*(3*x-1)) - (x-1)^2 * (3*y*(3*y-1)) =
    3*(y-x)*(5*(x-1)*(y-1) + 2*(x-1) + 2*(y-1)) by ring]
  have dx := sub_pos.mpr hx
  have dy := sub_pos.mpr hy
  have dxy := sub_pos.mpr hxy
  positivity

theorem heldStation {x y k : ℝ} (hx : 1 < x) (hxy : x < y)
    (cal : warped x = k * original x) : warped y < k * original y := by
  obtain ⟨a, b⟩ := widths x hx
  obtain ⟨c, d⟩ := widths y (hx.trans hxy)
  have h := ratioDecreases hx hxy
  rw [(div_eq_iff (a.trans b).ne').mpr cal] at h
  exact (div_lt_iff₀ (c.trans d)).mp h

assert_no_sorry sameLapse
assert_no_sorry gap
assert_no_sorry widths
assert_no_sorry ratioDecreases
assert_no_sorry heldStation

end
end V5World.RadarWidth
