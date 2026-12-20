import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-!
# What two finite survey radii determine in the central Einstein theorem

This is a reader for the supplied common reconstruction, with the profile
in eq:opening. The theorem does not identify a Latch mark with that opening.
The squared rate is an independent input to the clock version of the reader.
-/

namespace UnisonLatch.Centre

noncomputable section

def contrast (s r Q : ℝ) : ℝ := 4 * (1 / 2 - Q) / (s * r^2)

def clock (s r nu : ℝ) : ℝ := contrast s r (2 * nu^2 / s^2)

def response (g x : ℝ) : ℝ := g / (1 + x)

def recover (A B : ℝ) : ℝ := 15 * A * B / (16 * A - B)

def predict (A B : ℝ) : ℝ := 16 * A * B / (17 * A - B)

/-- d = E times the squared projection on the axis. -/
theorem from_opening (z d s r : ℝ) (hs : 0 < s) (hr : 0 < r) :
    contrast s r (1 / 2 - z * s * d * r^2 / (28 * (1 + (d * r^2 / 14)^2))) =
    response (z * d / 7) ((d * r^2 / 14)^2) := by
  unfold contrast response
  have hn : 0 < 1 + (d * r^2 / 14)^2 := by positivity
  field_simp
  ring

theorem clock_check (s r nu Q : ℝ) (hs : 0 < s)
    (rate : 2 * nu^2 = Q * s^2) : clock s r nu = contrast s r Q := by
  unfold clock
  rw [rate, mul_div_cancel_right₀ Q (by positivity : s^2 ≠ 0)]

theorem half_radius (d r : ℝ) :
    (d * (r/2)^2 / 14)^2 = (d * r^2 / 14)^2 / 16 := by ring

theorem central (g x : ℝ) (hx : 0 ≤ x) :
    recover (response g x) (response g (x / 16)) = g := by
  by_cases h : g = 0
  · simp [h, response, recover]
  have hp : 0 < 1 + x := by positivity
  have hq : 0 < 1 + x/16 := by positivity
  have factor : 16 * response g x - response g (x/16) =
      15 * g / ((1+x) * (1+x/16)) := by
    unfold response
    field_simp
    ring
  unfold recover
  rw [factor]
  unfold response
  field_simp


theorem held (g x : ℝ) (hx : 0 ≤ x) :
    predict (response g x) (response g (x / 16)) =
      response g (x / 256) := by
  by_cases h : g = 0
  · simp [h, response, predict]
  have hp : 0 < 1 + x := by positivity
  have hq : 0 < 1 + x/16 := by positivity
  have hr : 0 < 1 + x/256 := by positivity
  have factor : 17 * response g x - response g (x/16) =
      16 * g * (1+x/256) / ((1+x) * (1+x/16)) := by
    unfold response
    field_simp
    ring
  unfold predict
  rw [factor]
  unfold response
  field_simp


theorem three_axes (z E b c d x y w : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hw : 0 ≤ w) :
    recover (response (z*E*b^2/7) x) (response (z*E*b^2/7) (x/16)) +
    recover (response (z*E*c^2/7) y) (response (z*E*c^2/7) (y/16)) +
    recover (response (z*E*d^2/7) w) (response (z*E*d^2/7) (w/16)) =
    z*E*(b^2+c^2+d^2)/7 := by
  rw [central _ _ hx, central _ _ hy, central _ _ hw]
  ring

/-- A robust bound even if the measured contrast could be zero.
Here e is the quoted error on A after normalizing the contrast. -/
theorem unresolved (g x X e A : ℝ) (hx : 0 ≤ x) (cap : x ≤ X)
    (err : |response g x - A| ≤ e) :
    |g| ≤ (|A| + e) * (1 + X) := by
  have nonneg : 0 ≤ e := (abs_nonneg _).trans err
  have h : |response g x| ≤ |A| + e := by
    calc
      _ = |A + (response g x - A)| := by ring_nf
      _ ≤ |A| + |response g x - A| := abs_add_le _ _
      _ ≤ _ := by linarith
  unfold response at h
  rw [abs_div, abs_of_pos (by positivity : 0 < 1+x)] at h
  exact ((div_le_iff₀ (by positivity : 0 < 1+x)).mp h).trans
    (mul_le_mul_of_nonneg_left (by linarith) (by positivity))

assert_no_sorry unresolved
assert_no_sorry from_opening
assert_no_sorry clock_check
assert_no_sorry half_radius
assert_no_sorry central
assert_no_sorry held
assert_no_sorry three_axes

end
end UnisonLatch.Centre
