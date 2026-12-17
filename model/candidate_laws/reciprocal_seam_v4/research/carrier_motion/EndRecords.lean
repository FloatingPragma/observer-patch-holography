import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Terminal presence readings on the registered nine-holder release.
The earlier detector is read on a separate copy and its answer is discarded.
The scheduling, angular calibration and dynamical premises are explicit. -/

namespace ReciprocalSeamV4.EndRecords

theorem path (r s d : ℕ) (turns : r + s + 1 = d) :
    (1+r) + (1+s) = d+1 := by omega

/-- At a trivalent contact the three labels are distinct. F, E and H
report labels 2, 1 and 0. Orient each variable by its two site names. -/
theorem labels (ab bc cd dg gi : ℕ)
    (b : ab < 3 ∧ bc < 3 ∧ ab ≠ bc ∧ ab ≠ 2 ∧ bc ≠ 2)
    (c : bc ≠ cd)
    (d : cd < 3 ∧ dg < 3 ∧ cd ≠ dg ∧ cd ≠ 1 ∧ dg ≠ 1)
    (g : gi < 3 ∧ gi ≠ dg ∧ gi ≠ 0 ∧ dg ≠ 0) :
    ab = 0 ∧ bc = 1 ∧ cd = 0 ∧ dg = 2 ∧ gi = 1 := by omega

/-- The three pairwise products are -q. The three displacements
AF, AE, AH have determinant -2 in this basis. -/
theorem frame (q : ℝ) (pos : 0 < q) (angle : 5*q^2 = 1) :
    0 < 4*(1-3*q^2-2*q^3) := by
  have h : 0 < 1-2*q := by nlinarith
  rw [show 4*(1-3*q^2-2*q^3) = (2*(1+q))^2*(1-2*q) by ring]
  exact mul_pos (pow_pos (by linarith) 2) h

noncomputable def weight (r i : ℝ) := r^2 + i^2

/-- Two branches of a local test and the interference lost on
discarding its outcome. -/
theorem histories (r i u v : ℝ) :
    weight u v + weight (r-u) (i-v) =
    weight r i - 2*(u*(r-u) + v*(i-v)) := by
  unfold weight
  ring

/-- Real and imaginary parts of the two incoming amplitudes.
The undisturbed contact conserves their total presence probability.
The split histories give half that sum at the tested end. -/
theorem exchange (a b c d : ℝ) :
    let left := weight ((a+b+c-d)/2) ((b-a+c+d)/2)
    let right := weight ((a-b+c+d)/2) ((b+a+d-c)/2)
    let split := weight ((a+b)/2) ((b-a)/2) + weight ((c-d)/2) ((c+d)/2)
    left + right = weight a b + weight c d ∧
    2*split = weight a b + weight c d ∧ 2*split - left = right := by
  dsimp [weight]
  exact ⟨by ring, by ring, by ring⟩

/-- D and G redistribute the sum from DE and GI before the last
contact at H. C follows by counting the mark once. -/
theorem recover (a b c d e f g h i wA wE wH wI xH d₀ g₀ g₁ : ℝ)
    (atA : 2*wA = a + b) (atE : 2*wE = e + d₀)
    (atI : 2*wI = i + g₀) (beforeH : 2*wH = xH + g₁)
    (between : d + g₁ = d₀ + g₀) (afterH : 2*wH = h + g)
    (total : a+b+c+d+e+f+g+h+i = 1) :
    b = 2*wA-a ∧ g = 2*wH-h ∧
    d = (2*wE-e) + (2*wI-i) - (2*wH-xH) ∧
    c = 1 - 2*wA - 2*wE - 2*wI - f - xH := by
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

theorem consecutive (wF yF wA xA b : ℝ)
    (afterF : 2*wF = yF+b) (beforeA : 2*wA = xA+b) :
    2*wF-yF = 2*wA-xA := by linarith

/-- A simultaneous change of the two vector weights by the sole
relation cannot remove both. It also introduces two fresh readings. -/
theorem independent (x : ℝ) : ¬ (-1-x = 0 ∧ 0-2*x = 0) := by
  rintro ⟨a,b⟩
  linarith

/-- The passive witness has zero total and changes all three
coordinates. Only the diagonal entries at B, C, D, G can contribute. -/
theorem hidden (b c d g : ℝ) (hb : b = -8) (hc : c = 24)
    (hd : d = -8) (hg : g = -8) :
    b+c+d+g = 0 ∧ d+g = -16 ∧ b = -8 ∧ -g = 8 := by
  exact ⟨by linarith, by linarith, hb, by linarith⟩

theorem velocity (a b origin step : ℝ) :
    ((b*step+origin)-(a*step+origin))/5 = ((b-a)/5)*step := by ring

/-- Squared ranges from F in the three calibrated step directions. -/
noncomputable def radial (q x y z : ℝ) :=
  (1+q)*(x^2+y^2+z^2)-q*(x+y+z)^2

theorem echoes (q : ℝ) :
    let a := radial q (-1) 0 1
    let e := radial q 1 (-2) 1
    let h := radial q 2 (-1) 0
    let i := radial q 1 0 0
    i = 1 ∧ a = 2+2*q ∧ e = 3*a ∧ h = 2*a+i := by
  dsimp [radial]
  exact ⟨by ring, by ring, by ring, by ring⟩

/-- Ratio squared exceeds 25/9 in either ordering. -/
theorem separation (q : ℝ) (pos : 0 < q) (angle : 5*q^2 = 1) :
    25/9 < 2+2*q ∧ (25/9 : ℝ) < (49/4)/3 := by
  constructor
  · by_contra! h
    nlinarith
  · norm_num

/-- t is the shorter true duration and T the longer one. The
optical premise bounds their ratio from below by the range ratio.
The clock readings need only have relative errors at most 1/4. -/
theorem resolved (r t T x y : ℝ) (hs : 0 < t) (hl : 0 ≤ T)
    (gap : 25/9 < r) (light : r*t^2 ≤ T^2)
    (early : |x-t| ≤ t/4) (late : |y-T| ≤ T/4) : x < y := by
  have h : 5*t < 3*T := by
    by_contra! wrong
    have b := mul_nonneg (sub_nonneg.mpr wrong) (show 0 ≤ 5*t+3*T by linarith)
    nlinarith only [b, light, mul_lt_mul_of_pos_right gap (sq_pos_of_pos hs)]
  linarith [(abs_le.mp early).2, (abs_le.mp late).1]

assert_no_sorry path
assert_no_sorry labels
assert_no_sorry frame
assert_no_sorry histories
assert_no_sorry exchange
assert_no_sorry recover
assert_no_sorry consecutive
assert_no_sorry independent
assert_no_sorry hidden
assert_no_sorry velocity
assert_no_sorry echoes
assert_no_sorry separation
assert_no_sorry resolved

end ReciprocalSeamV4.EndRecords
