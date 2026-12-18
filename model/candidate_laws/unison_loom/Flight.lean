import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications for three ordered observations. The timelike
geodesic equation, calibration of the sky and identification of the
carrier are explicit hypotheses in FLIGHT.md. -/
namespace Loom.Flight
noncomputable section

/-- A fixed plane through the centre cannot separate an interior
visit from both outer visits when interpolation weights are positive. -/
theorem plane {a b c p q : ℝ} (ha : 0 < a) (hc : 0 < c)
    (hp : 0 < p) (hq : 0 < q) (law : b = p*a+q*c) : 0 < b := by
  rw [law]
  exact add_pos (mul_pos hp ha) (mul_pos hq hc)

/-- In a finite list of coordinates, a repeated ray fixes the middle
ray too, with a positive radius, or the centre if the vector is zero. -/
theorem repeat_ray {ι : Type} (ray mid : ι → ℝ) (r s p q : ℝ)
    (hr : 0 < r) (hs : 0 < s) (hp : 0 < p) (hq : 0 < q)
    (law : ∀ i, mid i = p*(r*ray i)+q*(s*ray i)) :
    ∃ t : ℝ, 0 < t ∧ ∀ i, mid i = t*ray i := by
  refine ⟨p*r+q*s, add_pos (mul_pos hp hr) (mul_pos hq hs), ?_⟩
  intro i
  rw [law]
  ring

/-- In de Sitter write a plane coordinate minus a fixed threshold
as f(t)/t with t positive and f quadratic. The two secant slope
differences have the same sign up to positive factors. -/
theorem no_alternation (a b c u v w z : ℝ)
    (huv : u < v) (hvw : v < w) (hwz : w < z)
    (p : 0 < a*u^2+b*u+c) (q : a*v^2+b*v+c < 0)
    (r : 0 < a*w^2+b*w+c) (s : a*z^2+b*z+c < 0) : False := by
  have diff (i j : ℝ) :
      a*j^2+b*j+c-(a*i^2+b*i+c) = (j-i)*(a*(i+j)+b) := by ring
  have neg (i j : ℝ) (lt : i < j) (hi : 0 < a*i^2+b*i+c)
      (hj : a*j^2+b*j+c < 0) : a*(i+j)+b < 0 := by
    have h : (j-i)*(a*(i+j)+b) < 0 := by rw [← diff]; linarith
    exact neg_of_mul_neg_right h (sub_nonneg.mpr lt.le)
  have down := neg u v huv p q
  have last := neg w z hwz r s
  have rise : 0 < (w-v)*(a*(v+w)+b) := by rw [← diff]; linarith
  have up := pos_of_mul_pos_right rise (sub_nonneg.mpr hvw.le)
  rcases le_total a 0 with h | h
  · have k := mul_nonpos_of_nonpos_of_nonneg h (show 0 ≤ w-u by linarith)
    linarith
  · have k := mul_nonneg h (show 0 ≤ z-v by linarith)
    linarith

/-- The positive part of the projected forcing integrated over the
track bounds the two one-sided changes in slope. This proves the
dimensionless impulse bound once the two Green kernel bounds hold. -/
theorem impulse {d u v I : ℝ} (hd : 0 ≤ d) (hu : 0 < u) (hv : 0 < v)
    (h : 2*d/u + 2*d/v ≤ I) : 8*d ≤ (u+v)*I := by
  have h' := mul_le_mul_of_nonneg_left h (add_pos hu hv).le
  refine le_trans ?_ h'
  have pos := mul_nonneg hd (sq_nonneg (u-v))
  field_simp
  linarith

/-- No change of a common input can change which of two readings wins. -/
theorem common (e f x y : ℝ) : e+x > e+y ↔ f+x > f+y := by
  constructor <;> intro h <;> linarith

assert_no_sorry plane
assert_no_sorry repeat_ray
assert_no_sorry no_alternation
assert_no_sorry impulse
assert_no_sorry common
end
end Loom.Flight
