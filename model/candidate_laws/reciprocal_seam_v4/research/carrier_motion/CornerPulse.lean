import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar steps in the observer comparison. The face incidence, finite
dictionary and pulse records are checked by the experiments. The planar
calibration and use of the same positive normal are hypotheses. -/
namespace ReciprocalSeamV4.CornerPulse

/-- One row of the second order recurrence has nonnegative current
coefficients summing to two. An integer division can add one unit. -/
theorem rounding (current previous error bound : ℝ)
    (hc : current ≤ 2*bound) (hp : previous ≤ bound/3)
    (he : error ≤ current + previous + 1) (hb : 3 ≤ bound) :
    error ≤ 3*bound := by linarith

/-- At the stated precision the recurrence error is smaller than
one millionth of a detector step. -/
theorem precision : (3:ℕ)^50 * 10^7 * 10^6 < 10^39 := by norm_num

/-- A single discriminating time excludes a competing pulse even
when both calibrated templates can move. -/
theorem uniqueTape (x y record actual alt : ℝ)
    (gap : 65 ≤ y-x) (hx : actual-x ≤ 1) (hy : y-alt ≤ 1)
    (e : record-actual ≤ 10) (f : alt-record ≤ 10) : False := by
  linarith

/-- A common denominator 1+i for active and idle complex amplitudes.
The real and imaginary numerators are integers on the given inputs. -/
theorem gaussianStep (a b c d : ℤ) :
    ((a-d)^2+(b+c)^2)+((c-b)^2+(d+a)^2) =
    2*((a^2+b^2)+(c^2+d^2)) ∧
    (a-b)^2+(a+b)^2=2*(a^2+b^2) := by
  constructor <;> ring

/-- A single equal pair, in its axial and transverse frame. Two
bisector tests and equal readings at the two ends fix the centre. -/
theorem bisector (x y h a : ℝ) (ha : 0 < a)
    (centre : x^2+y^2+h^2=a^2)
    (second : x^2+(y-1)^2+h^2=a^2+1)
    (ends : (x-a)^2+y^2+h^2=(x+a)^2+y^2+h^2) :
    x=0 ∧ y=0 ∧ h^2=a^2 := by
  have hz : x*a=0 := by linarith
  have hx := (mul_eq_zero.mp hz).resolve_right ha.ne'
  have hy : y=0 := by linarith
  refine ⟨hx,hy,?_⟩
  rw [hx,hy] at centre
  linarith

/-- Inverse planar readings of a midpoint plus width average linearly. -/
theorem harmonic (x y a : ℝ) :
    ((1+(x-a)^2+y^2)+(1+(x+a)^2+y^2))/2 =
    1+x^2+y^2+a^2 := by ring

/-- The stationary probability of a repeated comparison is forced by
the pass probability and the total probability of a decision. -/
theorem gate (p r a : ℝ) (hp : 0 < p) (hr : 0 < r)
    (trial : a = p + (1-p*r)*a) : a=1/r := by
  have eq : p*(r*a-1)=0 := by linarith
  have hz := (mul_eq_zero.mp eq).resolve_left hp.ne'
  field_simp
  linarith

/-- Equal second moments of two independent sightings. The product
of the means is the cross term by independence. -/
theorem twoCopies (u x : ℝ) : (u+u-2*x*x)/2=u-x^2 := by ring

/-- Replacing independent squared widths by a common signed normal. -/
theorem sameSide (r h k : ℝ) :
    r+h^2+k^2-2*h*k = r+(h-k)^2 := by ring

/-- The spread does not vanish on a hidden mixture of two
positive-width preparations. -/
theorem mixture (t a b d : ℝ) (ht : 0 ≤ t) (hz : t ≤ 1)
    (ha : 0 < a) (hb : 0 < b) (hd : 0 ≤ d) :
    0 < (1-t)*a + t*b + t*(1-t)*d := by
  have h : 0 ≤ 1-t := by linarith
  have h1 := mul_nonneg (mul_nonneg ht h) hd
  rcases ht.eq_or_lt with he|he
  · subst t
    simpa
  · linarith [mul_nonneg h ha.le, mul_pos he hb]

/-- In resolution units the one-bit coincidence correction is
fixed by the two measured self comparisons. -/
theorem oneBit (p q s t r : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hs : s=21*p*p) (ht : t=21*q*q) :
    (0 ≤ 21*p*q) ∧ (21*p*q)^2 = s*t ∧
    r + s/2 + t/2 - 21*p*q = r + 21/2*(p-q)^2 := by
  subst s
  subst t
  refine ⟨mul_nonneg (mul_nonneg (by norm_num) hp) hq, ?_, ?_⟩ <;> ring

/-- The two local output channels preserve each self comparison
for every splitting frequency. -/
theorem splitSelf (s f : ℝ) : s*f + s*(1-f) = s := by ring

/-- The vertical displacement times the signed planar base area.
The last two heights do not enter. -/
theorem threeDirections (s : ℝ) (hs : s^2=3) :
    1/s*((5/(8*s))*(5/8) - (3/(16*s))*(3/16)) = 91/768 := by
  have h : s ≠ 0 := by intro z; rw [z] at hs; norm_num at hs
  field_simp
  nlinarith

assert_no_sorry rounding
assert_no_sorry precision
assert_no_sorry uniqueTape
assert_no_sorry gaussianStep
assert_no_sorry bisector
assert_no_sorry harmonic
assert_no_sorry gate
assert_no_sorry twoCopies
assert_no_sorry sameSide
assert_no_sorry mixture
assert_no_sorry oneBit
assert_no_sorry splitSelf
assert_no_sorry threeDirections
end ReciprocalSeamV4.CornerPulse
