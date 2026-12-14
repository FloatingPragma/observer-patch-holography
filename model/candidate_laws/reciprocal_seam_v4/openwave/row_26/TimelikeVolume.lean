import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The scalar volume bounds for null and timelike chords. Geometry,
the moment identities and physical calibration are separate hypotheses. -/

namespace ReciprocalSeam.TimelikeVolume

def gap (t : ℝ) := t^3 - 3*t + 2

theorem nonneg {t : ℝ} (ht : 0 ≤ t) : 0 ≤ gap t := by
  unfold gap
  nlinarith only [mul_nonneg (sq_nonneg (t-1)) (show 0 ≤ t+2 by linarith)]

/-- t is the local speed divided by its rim value, z the normalized
lapse, b the positive square root of two. -/
theorem squeeze {t z b : ℝ} (ht : 0 ≤ t) (hz : 0 ≤ z) (hb : 0 ≤ b)
    (h : z^2+t^2 = 2) (hb2 : b^2 = 2) :
    4-3*t+(b-2)*gap t ≤ z^3 ∧ z^3 ≤ 4-3*t+(b-1)*gap t := by
  have ht' : t ≤ b := by nlinarith [sq_nonneg z]
  have hz' : z ≤ b := by nlinarith [sq_nonneg t]
  have hb' : 5/4 ≤ b := by nlinarith
  have hg : 0 ≤ 2*b-5/2 := by linarith
  have hp : 0 < (z+1)^2 := by nlinarith [sq_nonneg z]
  have haux : (z-1)^2*(z+1)^2 = (t-1)^2*(t+1)^2 := by
    rw [← mul_pow, ← mul_pow]
    have e : (z-1)*(z+1) = -((t-1)*(t+1)) := by nlinarith
    rw [e, neg_sq]
  have lower : (2*b-5/2)*(z+1)^2 ≤ z+1/2 := by
    have e : (2*b-5/2)*(b+1)^2 = b+1/2 := by
      nlinarith only [hb2, congrArg (fun x : ℝ => b*x) hb2]
    have q : (2*b-5/2)*(b+2) ≥ 1 := by nlinarith
    nlinarith only [e, mul_nonneg (sub_nonneg.mpr hz') (sub_nonneg.mpr q),
      mul_nonneg (mul_nonneg hg hz) (sub_nonneg.mpr hz')]
  have lo : (t-1)^2*(2*b-5/2) ≤ (z-1)^2*(z+1/2) := by
    apply le_of_mul_le_mul_right _ hp
    have a := mul_le_mul_of_nonneg_left lower (sq_nonneg (z-1))
    have c := mul_nonneg (mul_nonneg (sq_nonneg (t-1)) hg)
      (show 0 ≤ (t+1)^2-1 by nlinarith [sq_nonneg t])
    nlinarith only [a, c, congrArg (fun x : ℝ => (2*b-5/2)*x) haux]
  have hi : (z-1)^2*(z+1/2) ≤ (t-1)^2*(t+1)^2/2 := by
    nlinarith only [haux, mul_nonneg (sq_nonneg (z-1)) (sq_nonneg z)]
  have id : z^3-4+3*t = (z-1)^2*(z+1/2)-3/2*(t-1)^2 := by
    nlinarith only [h]
  unfold gap
  constructor
  · have hb'' : 0 ≤ 2-b := by nlinarith
    nlinarith only [id, lo, mul_nonneg (sq_nonneg (t-1)) (mul_nonneg hb'' ht)]
  · have u : (t+1)^2/2-3/2 ≤ (b-1)*(t+2) := by
      nlinarith only [hb2, mul_nonneg (sub_nonneg.mpr ht')
        (show 0 ≤ t+4-b by nlinarith)]
    nlinarith only [id, hi, mul_le_mul_of_nonneg_left u (sq_nonneg (t-1))]

assert_no_sorry nonneg
assert_no_sorry squeeze
end ReciprocalSeam.TimelikeVolume
