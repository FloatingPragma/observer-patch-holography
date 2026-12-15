import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four ordered observations of one fixed quadratic ratio. The physical
identification of the pilot and the increasing parameter is a premise.
Only positivity at the sampled denominators is needed. -/

namespace ReciprocalSeam.ThreeCrossings

noncomputable def quad (a b c t : ℝ) := a*t^2 + b*t + c

theorem secant (a b c x y : ℝ) :
    quad a b c y - quad a b c x = (y-x)*(a*(x+y)+b) := by
  unfold quad
  ring

/-- At a strict local maximum among three ordered samples the leading
coefficient must be negative. No equal spacing is assumed. -/
theorem peak {a b c x y z : ℝ} (xy : x < y) (yz : y < z)
    (up : quad a b c x < quad a b c y) (down : quad a b c z < quad a b c y) :
    a < 0 := by
  have h := sub_pos.mpr up
  have k := sub_pos.mpr down
  rw [secant] at h
  rw [secant] at k
  have u := pos_of_mul_pos_right h (sub_nonneg.mpr xy.le)
  have v := neg_of_mul_pos_right k (sub_nonpos.mpr yz.le)
  by_contra! hn
  linarith [mul_nonneg hn (sub_nonneg.mpr (xy.trans yz).le)]

theorem noAlternation {a b c x y z w : ℝ} (xy : x < y) (yz : y < z) (zw : z < w)
    (hx : quad a b c x < 0) (hy : 0 < quad a b c y)
    (hz : quad a b c z < 0) (hw : 0 < quad a b c w) : False := by
  have h := peak xy yz (hx.trans hy) (hz.trans hy)
  have k : -a < 0 := by
    apply peak (b := -b) (c := -c) yz zw
    · unfold quad at *
      linarith
    · unfold quad at *
      linarith
  exact (neg_pos.mpr h).not_ge k.le

noncomputable def reading (a b c d e f t : ℝ) := quad a b c t / quad d e f t

theorem below {a b c d e f t r : ℝ} (hd : 0 < quad d e f t) :
    reading a b c d e f t < r ↔ quad (a-r*d) (b-r*e) (c-r*f) t < 0 := by
  unfold reading
  rw [div_lt_iff₀ hd]
  unfold quad
  constructor <;> intro h <;> linarith

theorem above {a b c d e f t r : ℝ} (hd : 0 < quad d e f t) :
    r < reading a b c d e f t ↔ 0 < quad (a-r*d) (b-r*e) (c-r*f) t := by
  unfold reading
  rw [lt_div_iff₀ hd]
  unfold quad
  constructor <;> intro h <;> linarith

theorem belowFirst {a b c d e f r x y z w : ℝ}
    (xy : x < y) (yz : y < z) (zw : z < w)
    (dx : 0 < quad d e f x) (dy : 0 < quad d e f y)
    (dz : 0 < quad d e f z) (dw : 0 < quad d e f w)
    (hx : reading a b c d e f x < r) (hy : r < reading a b c d e f y)
    (hz : reading a b c d e f z < r) (hw : r < reading a b c d e f w) : False :=
  noAlternation xy yz zw ((below dx).mp hx) ((above dy).mp hy)
    ((below dz).mp hz) ((above dw).mp hw)

theorem aboveFirst {a b c d e f r x y z w : ℝ}
    (xy : x < y) (yz : y < z) (zw : z < w)
    (dx : 0 < quad d e f x) (dy : 0 < quad d e f y)
    (dz : 0 < quad d e f z) (dw : 0 < quad d e f w)
    (hx : r < reading a b c d e f x) (hy : reading a b c d e f y < r)
    (hz : r < reading a b c d e f z) (hw : reading a b c d e f w < r) : False := by
  have flip (t : ℝ) : reading (-a) (-b) (-c) d e f t = -reading a b c d e f t := by
    unfold reading quad
    rw [← neg_div]
    congr 1
    ring
  apply belowFirst (a := -a) (b := -b) (c := -c) (r := -r) xy yz zw dx dy dz dw
  · rw [flip]
    exact neg_lt_neg hx
  · rw [flip]
    exact neg_lt_neg hy
  · rw [flip]
    exact neg_lt_neg hz
  · rw [flip]
    exact neg_lt_neg hw

assert_no_sorry secant
assert_no_sorry peak
assert_no_sorry noAlternation
assert_no_sorry below
assert_no_sorry above
assert_no_sorry belowFirst
assert_no_sorry aboveFirst

end ReciprocalSeam.ThreeCrossings
