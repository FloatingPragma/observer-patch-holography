import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A clock compares two targets at a time. The calibration of tied readings
as equal ranges is an input. No shared time coordinate or dimension is given. -/

namespace ReciprocalSeamV4.RangeOrder
open scoped InnerProductSpace

section Axes
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

theorem difference (p q x y : V) :
    2 * ⟪p-q, x-y⟫_ℝ =
      (‖q-x‖^2 - ‖q-y‖^2) - (‖p-x‖^2 - ‖p-y‖^2) := by
  simp only [norm_sub_sq_real, inner_sub_left, inner_sub_right]
  ring

theorem perpendicular (p q x y : V)
    (hp : ‖p-x‖ = ‖p-y‖) (hq : ‖q-x‖ = ‖q-y‖) :
    ⟪p-q, x-y⟫_ℝ = 0 := by
  have h := difference p q x y
  rw [hp, hq] at h
  linarith

/-- Six comparisons made by four senders. Nonzero separations within
the three pairs are needed for the conclusion about dimension. -/
theorem axes (a b d e f g : V)
    (ba : ‖b-a‖ = ‖b-f‖) (da : ‖d-a‖ = ‖d-f‖)
    (be : ‖b-e‖ = ‖b-g‖) (de : ‖d-e‖ = ‖d-g‖)
    (ae : ‖a-e‖ = ‖a-g‖) (fe : ‖f-e‖ = ‖f-g‖) :
    ⟪d-b, a-f⟫_ℝ = 0 ∧ ⟪d-b, e-g⟫_ℝ = 0 ∧ ⟪a-f, e-g⟫_ℝ = 0 :=
  ⟨perpendicular d b a f da ba, perpendicular d b e g de be,
    perpendicular a f e g ae fe⟩

theorem independent (u h k : V)
    (hu : u ≠ 0) (hh : h ≠ 0) (hk : k ≠ 0)
    (uh : ⟪u,h⟫_ℝ = 0) (uk : ⟪u,k⟫_ℝ = 0) (hK : ⟪h,k⟫_ℝ = 0)
    (x y z : ℝ) (zero : x • u + y • h + z • k = 0) :
    x = 0 ∧ y = 0 ∧ z = 0 := by
  have f (w : V) : x * ⟪u,w⟫_ℝ + y * ⟪h,w⟫_ℝ + z * ⟪k,w⟫_ℝ = 0 := by
    rw [← real_inner_smul_left, ← real_inner_smul_left, ← real_inner_smul_left,
        ← inner_add_left, ← inner_add_left, zero, inner_zero_left]
  have a := f u
  have b := f h
  have c := f k
  rw [real_inner_comm u h, real_inner_comm u k] at a
  rw [real_inner_comm h k] at b
  simp only [uh, uk, hK, mul_zero, add_zero, zero_add, mul_eq_zero,
    inner_self_eq_zero, hu, hh, hk, or_false] at a b c
  exact ⟨a,b,c⟩

theorem finiteError (p q x y : V) (δ : ℝ)
    (hp : |‖p-x‖^2 - ‖p-y‖^2| ≤ δ)
    (hq : |‖q-x‖^2 - ‖q-y‖^2| ≤ δ) :
    |⟪p-q, x-y⟫_ℝ| ≤ δ := by
  have h := difference p q x y
  rw [abs_le] at hp hq ⊢
  constructor <;> linarith

end Axes

theorem mixed (x y d c : ℝ) (h : |c| ≤ d) :
    -d * (x^2+y^2) ≤ 2*c*x*y := by
  obtain ⟨lo,hi⟩ := abs_le.mp h
  have p := mul_nonneg (show 0 ≤ d+c by linarith) (sq_nonneg (x+y))
  have q := mul_nonneg (show 0 ≤ d-c by linarith) (sq_nonneg (x-y))
  nlinarith only [p,q]

/-- The three full displacements retain a positive Gram matrix if
twice the calibrated error is below the least squared length. -/
theorem finiteRank (x y z m d u h k a b c : ℝ)
    (hu : m ≤ u) (hh : m ≤ h) (hk : m ≤ k)
    (ha : |a| ≤ d) (hb : |b| ≤ d) (hc : |c| ≤ d)
    (calibrated : 2*d < m) (nontrivial : 0 < x^2+y^2+z^2) :
    0 < u*x^2 + h*y^2 + k*z^2 + 2*a*x*y + 2*b*x*z + 2*c*y*z := by
  have bound := mul_pos (sub_pos.mpr calibrated) nontrivial
  nlinarith only [bound, mixed x y d a ha, mixed x z d b hb, mixed y z d c hc,
    mul_le_mul_of_nonneg_right hu (sq_nonneg x), mul_le_mul_of_nonneg_right hh (sq_nonneg y),
    mul_le_mul_of_nonneg_right hk (sq_nonneg z)]

/-- Each wing in a three-dimensional solution. Its midpoint is on
the central line. The outside pair is distinct and the unit is BC. -/
theorem wing (s r : ℝ) (distinct : 0 < r)
    (far : s^2 + r = 4*r) (near : (s-1)^2 + r = 1) :
    s = 3/2 ∧ r = 3/4 := by
  have h : s = 2*r := by nlinarith
  have factor : r * (4*r-3) = 0 := by rw [h] at far; nlinarith
  have := (mul_eq_zero.mp factor).resolve_left distinct.ne'
  constructor <;> linarith

/-- Recover a scalar coordinate from the three mean displacements. -/
theorem balanced (a b c d e f g : ℝ)
    (left : a+f+c = 3*b) (middle : b+d = 2*c) (right : e+g+c = 3*d) :
    let u := (d-b)/2
    let h := (a-f)/2
    let k := (e-g)/2
    a-c = -3*u/2+h ∧ b-c = -u ∧ d-c = u ∧ e-c = 3*u/2+k ∧
    f-c = -3*u/2-h ∧ g-c = 3*u/2-k := by
  dsimp only
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- The five squared-range differences on A and C in units BC = 1.
r and s are transverse squared lengths, x,y,z the three mixed products. -/
theorem twoClocks (r s x y z : ℝ)
    (acf : 9/4-3*r-3*x = 0) (aeg : 12*y-4*z = 0)
    (cae : r-s-3*x-3*y = 0) (caf : -6*x = 0) (cag : r-s-3*x+3*y = 0) :
    r = 3/4 ∧ s = 3/4 ∧ x = 0 ∧ y = 0 ∧ z = 0 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem clocksBE (r s x y z : ℝ)
    (bac : -3/4+r-x = 0) (baf : -2*x = 0) (beg : 10*y = 0)
    (eaf : -12*x-4*z = 0) (ecg : 9/4-3*s+3*y = 0) :
    r = 3/4 ∧ s = 3/4 ∧ x = 0 ∧ y = 0 ∧ z = 0 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem clocksDF (r s x y z : ℝ)
    (daf : -10*x = 0) (dce : 3/4-s-y = 0) (dcg : 3/4-s+y = 0)
    (fac : -9/4+3*r-3*x = 0) (feg : 12*y+4*z = 0) :
    r = 3/4 ∧ s = 3/4 ∧ x = 0 ∧ y = 0 ∧ z = 0 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- The optics supplies addition along each route. Only order on B's
clock enters the test of the three spatial proposals. -/
theorem directOrTwice (a b : ℝ) (clock : ℝ → ℝ) (inc : StrictMono clock) :
    (clock (2*b) < clock (4*a) ↔ b < 2*a) ∧
    (clock (2*b) = clock (4*a) ↔ b = 2*a) ∧
    (clock (4*a) < clock (2*b) ↔ 2*a < b) := by
  rw [inc.lt_iff_lt, inc.injective.eq_iff, inc.lt_iff_lt]
  exact ⟨by constructor <;> intro h <;> linarith,
    by constructor <;> intro h <;> linarith, by constructor <;> intro h <;> linarith⟩

/-- Suppose the six adjacent ranges have a common unit. In the
balanced family, the two transverse vectors then have the same
length, and both are perpendicular to the central axis. -/
theorem unitSteps (r x : ℝ)
    (left : 1/4+r+x = 1) (right : 1/4+r-x = 1) :
    r = 3/4 ∧ x = 0 := by
  constructor <;> linarith

/-- For comoving light in noncontracting flat expansion, the average
conformal speed over a longer flight is no greater. The premise
"average" is the resulting inequality after squaring and clearing
denominators. Both flights start together. The time bound suffices
to exclude parallel transverse steps without exact simultaneity. -/
theorem oneClock (s ℓ t T z : ℝ)
    (short : s = 21/2 - 3*z/2) (long : ℓ = 21/2 + 3*z/2)
    (hs : 0 < s)
    (average : ℓ*t^2 ≤ s*T^2) (resolution : 3*T^2 < 4*t^2) :
    z < 1 := by
  have bound : 3*ℓ < 4*s := by
    apply lt_of_mul_lt_mul_right _ (sq_nonneg t)
    nlinarith only [average, mul_lt_mul_of_pos_left resolution hs]
  linarith

/-- Each pair of outer steps bounds one transverse length and one
mixed product. The unit is the central range. -/
theorem localError (r x : ℝ)
    (a : |(1/4+r+x)-1| ≤ 1/20) (b : |(1/4+r-x)-1| ≤ 1/20) :
    7/10 ≤ r ∧ r ≤ 4/5 ∧ |x| ≤ 1/20 := by
  rw [abs_le] at a b
  rw [abs_le]
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- T and t are the longer and shorter proper durations at A. The
two squared ranges are the mean plus and minus the absolute split. -/
theorem farError (m w t T : ℝ) (ht : 0 < t) (hT : 0 ≤ T)
    (hs : 0 < m - |w|) (clock : T ≤ 21/20*t)
    (average : (m + |w|)*t^2 ≤ (m - |w|)*T^2) :
    |w| ≤ m/20 := by
  have time : T^2 ≤ (21/20*t)^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr clock)
      (show 0 ≤ 21/20*t+T by linarith)]
  have cmp : m+|w| ≤ (m-|w|)*(21/20)^2 := by
    apply le_of_mul_le_mul_right _ (pow_pos ht 2)
    nlinarith only [average, mul_le_mul_of_nonneg_left time hs.le]
  linarith [abs_nonneg w]

theorem angleError (r s x y z : ℝ)
    (hr : r ≤ 4/5) (hs : s ≤ 4/5)
    (hx : |x| ≤ 1/20) (hy : |y| ≤ 1/20)
    (split : |6*y-2*z| ≤ (9+r+s-6*x)/20) :
    |z| ≤ 169/400 := by
  rw [abs_le] at hx hy split ⊢
  constructor <;> linarith

/-- The quadratic form is bounded below by .2275 times squared length.
This concerns the three displacement coefficients in the balanced family. -/
theorem oneClockRank (a b c r s x y z : ℝ)
    (hr : 7/10 ≤ r) (hs : 7/10 ≤ s)
    (hx : |x| ≤ 1/20) (hy : |y| ≤ 1/20) (hz : |z| ≤ 169/400) :
    91/400 * (a^2+b^2+c^2) ≤
      a^2 + r*b^2 + s*c^2 + 2*x*a*b + 2*y*a*c + 2*z*b*c := by
  nlinarith only [sq_nonneg a,
    mixed a b (1/20) x hx, mixed a c (1/20) y hy, mixed b c (169/400) z hz,
    mul_le_mul_of_nonneg_right hr (sq_nonneg b), mul_le_mul_of_nonneg_right hs (sq_nonneg c)]

/-- Comoving relays with unit BC and CD. Compare the three path lengths
through the same strictly increasing receiver clock on their domain. -/
theorem detour (b : ℝ) (short : b < 2) (clock : ℝ → ℝ) (inc : StrictMono clock) :
    clock (2*b) < clock (2+b) ∧ clock (2+b) < clock 4 :=
  ⟨inc (by linarith), inc (by linarith)⟩

assert_no_sorry difference
assert_no_sorry perpendicular
assert_no_sorry axes
assert_no_sorry independent
assert_no_sorry finiteError
assert_no_sorry mixed
assert_no_sorry finiteRank
assert_no_sorry wing
assert_no_sorry balanced
assert_no_sorry twoClocks
assert_no_sorry clocksBE
assert_no_sorry clocksDF
assert_no_sorry directOrTwice
assert_no_sorry unitSteps
assert_no_sorry oneClock
assert_no_sorry localError
assert_no_sorry farError
assert_no_sorry angleError
assert_no_sorry oneClockRank
assert_no_sorry detour

end ReciprocalSeamV4.RangeOrder
