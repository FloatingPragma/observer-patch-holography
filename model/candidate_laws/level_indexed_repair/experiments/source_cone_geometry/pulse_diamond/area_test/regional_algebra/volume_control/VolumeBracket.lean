import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace OPH.VolumeBracket

/-- Mixing the two redistributions in this ratio preserves mean volume.
The unknown positive and negative gaps may use any common unit. -/
theorem bracket (u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    ∃ w : ℝ, 0 ≤ w ∧ w ≤ 1 ∧ w*u - (1-w)*v = 0 := by
  have h : 0 < u+v := by linarith
  refine ⟨v/(u+v), div_nonneg hv.le h.le, (div_le_one h).mpr (by linarith), ?_⟩
  field_simp
  ring

/-- Two independently read entropy gains, one in each pair of preparation
settings. Each dominates a fraction of the gain at the end of its chord. -/
theorem chord_bound {w x y g : ℝ} (hx : w*g ≤ x) (hy : (1-w)*g ≤ y) :
    g ≤ x+y := by linarith

/-- The reference may leave slack. The new maximum may rise by drift.
The area gaps a and b include the common positive entropy-per-area factor.
Redistributing d of probability toward the rarer alternatives must make
at least one of those two area gaps large enough. -/
theorem area_or_slack {s t area bound slack drift d w a b gain : ℝ}
    (hd : 0 < d) (hw : 0 ≤ w) (hw' : w ≤ 1)
    (reference : bound ≤ s + area + slack)
    (other : t + (area - d*(w*a + (1-w)*b)) ≤ bound + drift)
    (increased : gain ≤ t-s) :
    gain ≤ slack + drift + d*max a b := by
  have x := mul_le_mul_of_nonneg_left (le_max_left a b) hw
  have y := mul_le_mul_of_nonneg_left (le_max_right a b) (sub_nonneg.mpr hw')
  have z : w*a + (1-w)*b ≤ max a b := by linarith only [x,y]
  have q := mul_le_mul_of_nonneg_left z hd.le
  linarith only [reference,other,increased,q]

/-- The measured gains add U and e, then remove U. Under positive
transferable volume weights, the exceptional ticket must supply more
than twice the normalized entropy slope, even if U has zero area. -/
theorem exceptional_ticket {w u e a b L : ℝ}
    (hw : 0 < w) (hu : 0 < u) (he : 0 < e) (ha : 0 ≤ a) (hL : 0 < L)
    (volume : w*(u+e) - (1-w)*u = 0)
    (stationary : w*(a+b) - (1-w)*a = L) : 2*L < b := by
  have h : 0 < (1-2*w)*u := by linarith only [volume, mul_pos hw he]
  have hw' := pos_of_mul_pos_left h hu.le
  have g := mul_nonneg hw'.le ha
  have j := mul_pos hw' hL
  apply lt_of_mul_lt_mul_left _ hw.le
  linarith only [stationary, g, j]

/-- On the measured illumination comparison only one positive term
disappears. Its sign cannot supply a positive normalized area gap. -/
theorem one_missing_hit {area10 area11 weight η : ℝ}
    (miss : area10 - area11 = weight) (hw : 0 < weight) (hη : 0 < η) :
    η * (area11 - area10) < 0 :=
  mul_neg_of_pos_of_neg hη (by linarith)

end OPH.VolumeBracket
