import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications of the two pulse records at H and K. The laws
of the receivers, the shared pair reference and the optical interpretation
are separate hypotheses. -/

namespace ReciprocalSeamV4.LoopPulse

/-- Outward differences. DG carries no transverse change and I has
only two active ports. Both identities hold sample by sample. -/
theorem aperture (h₂ h₈ h₀ g₃ g₁ i₂ i₈ k₁ k₃ k₁₀ : ℝ)
    (h : h₂+h₈+h₀=0) (g : g₃+g₁=0) (i : i₂+i₈=0) (k : k₁+k₃+k₁₀=0)
    (hg : h₀+g₃=0) (gi : g₁+i₂=0) (ik : i₈+k₁₀=0) :
    h₂+h₈=g₃ ∧ k₁+k₃ = -g₃ ∧ g₃ = -i₈ := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- Equal kicks and the same record input give identical readings
even if the listener changes settings using those readings. -/
theorem equalHistories {X Y : Type*} (F : ℕ → X → X) (read : ℕ → X → Y)
    (a b : ℕ → X) (start : a 0=b 0)
    (left : ∀ n, a (n+1)=F n (a n)) (right : ∀ n, b (n+1)=F n (b n)) :
    ∀ n, read n (a n) = read n (b n) := by
  have agree : ∀ n, a n=b n := by
    intro n
    induction n with
    | zero => exact start
    | succ n ih => rw [left,right,ih]
  intro n
  rw [agree n]

/-- The two pulse orientations are distinguished by the sign of the
I contribution. The blank false positive probability is a. -/
theorem responses (g i a b : ℝ) :
    a*(1-g-i)+(1-a)*g+(1-a)*i=a+(1-2*a)*(g+i) ∧
    (1-g-i)/2+(1-b)*g+b*i=1/2+(1/2-b)*(g-i) := by
  constructor <;> ring

/-- The recorded comparison cancels independent multiplicative
emitter and receiver gains. A strictly decreasing positive radial
response would give a positive determinant. -/
theorem radial (x y a b c d : ℝ)
    (px : 0 < y) (order : y < x) (gain : 0 < a*b*c*d) :
    (a*c*x)*(b*d*x) > (a*d*y)*(b*c*y) := by
  have h := mul_pos gain (mul_pos (sub_pos.mpr order)
    (show 0 < x+y by linarith))
  nlinarith only [h]

/-- An individual far range forces a positive duration excess
even at the extremes of a quarter relative error. -/
theorem farther (q t T x y : ℝ) (pos : 0 < q) (port : 5*q^2=1)
    (short : 0 < t) (long : 0 ≤ T) (speed : (2+2*q)*t^2 ≤ T^2)
    (near : |x-t| ≤ t/4) (far : |y-T| ≤ T/4) : x < y := by
  have gap : 25/9 < 2+2*q := by
    by_contra! wrong
    nlinarith
  have bound : 5*t < 3*T := by
    by_contra! wrong
    have b := mul_nonneg (sub_nonneg.mpr wrong) (show 0 ≤ 5*t+3*T by linarith)
    nlinarith only [b, speed, mul_lt_mul_of_pos_right gap (sq_pos_of_pos short)]
  linarith [(abs_le.mp near).2,(abs_le.mp far).1]

/-- Even separate launch and reception delays cannot make both
receiver traces coincide if their resolved times obey the crossed orders. -/
theorem twoOrigins (gh gk ih ik g i h k : ℝ) (fromG : gh < gk)
    (fromI : ik < ih) (atH : gh+g+h=ih+i+h) (atK : gk+g+k=ik+i+k) :
    False := by linarith

/-- A directed difference of probabilities measures the net
displacement at a contact in each coordinate. -/
theorem current (a b c d x y : ℝ) (sum : a+b=c+d) :
    (c*x+d*y)-(a*x+b*y)=(d-b)*(y-x) := by
  rw [show c=a+b-d by linarith]
  ring

theorem pooled (e o : ℝ) (sameRay : e=4/27)
    (perpendicular : (e+o)/2=5/54) :
    o=1/27 ∧ e=4*o := by
  constructor <;> linarith

theorem modular :
    Complex.exp (-(((Real.pi/(2*Real.log 4)*Real.log 4 : ℝ) : ℂ) * Complex.I)) =
      -Complex.I := by
  have hn : Real.log 4 ≠ 0 := (Real.log_pos (by norm_num : (1:ℝ)<4)).ne'
  rw [show Real.pi/(2*Real.log 4)*Real.log 4 = Real.pi/2 by field_simp,
    Complex.ofReal_div,Complex.ofReal_ofNat,Complex.exp_neg,
    Complex.exp_pi_div_two_mul_I,Complex.inv_I]

/-- The sign on the sixth visit reverses one displacement. The three
durations may each have their own positive calibration. -/
theorem velocityGram (q a b c : ℝ) (pos : 0<q) (port : 5*q^2=1)
    (pa : 0<a) (pb : 0<b) (pc : 0<c) :
    0 < a^2*b^2*c^2+2*(-a*b*q)*(a*c*q)*(b*c*q)-
         a^2*(b*c*q)^2-b^2*(a*c*q)^2-c^2*(-a*b*q)^2 := by
  have h : 0 < 1-2*q := by nlinarith
  have r := mul_pos (pow_pos (mul_pos (mul_pos (mul_pos pa pb) pc)
    (show 0 < 1+q by linarith)) 2) h
  ring_nf at r ⊢
  exact r

/-- Completing squares for the symmetric form from the raw filter counts.
The diagonal threshold has already been subtracted from this form. -/
theorem minorBound (a b c d e f x y z : ℝ)
    (one : 0 < a) (two : 0 < a*d-b^2)
    (three : 0 < a*d*f+2*b*c*e-a*e^2-d*c^2-f*b^2) :
    0 ≤ a*x^2+2*b*x*y+2*c*x*z+d*y^2+2*e*y*z+f*z^2 := by
  apply nonneg_of_mul_nonneg_right _ (mul_pos one two)
  rw [show a*(a*d-b^2)*(a*x^2+2*b*x*y+2*c*x*z+d*y^2+2*e*y*z+f*z^2) =
    (a*d-b^2)*(a*x+b*y+c*z)^2 + ((a*d-b^2)*y+(a*e-b*c)*z)^2 +
    a*(a*d*f+2*b*c*e-a*e^2-d*c^2-f*b^2)*z^2 by ring]
  exact add_nonneg (add_nonneg (mul_nonneg two.le (sq_nonneg _)) (sq_nonneg _))
    (mul_nonneg (mul_pos one three).le (sq_nonneg _))

/-- Measured rows u, v, w and any compatible true rows r, s, t in the
same units. D clears the recorded denominators. The proof is independent
of the number of filters, their directions and the receiver's frame. -/
theorem independentReadings {ι : Type*} [Fintype ι] (u v w r s t : ι → ℝ)
    (D a b c d e f : ℝ) (pos : 0 < D)
    (matrix : ∀ x y z : ℝ, 400 * (∑ i, (x*u i+y*v i+z*w i)^2) -
      D^2*(x^2+y^2+z^2) = a*x^2+2*b*x*y+2*c*x*z+d*y^2+2*e*y*z+f*z^2)
    (one : 0 < a) (two : 0 < a*d-b^2)
    (three : 0 < a*d*f+2*b*c*e-a*e^2-d*c^2-f*b^2)
    (error : 10000 * (∑ i, ((u i-r i)^2+(v i-s i)^2+(w i-t i)^2)) < D^2)
    (x y z : ℝ) (relation : ∀ i, x*r i+y*s i+z*t i = 0) :
    x = 0 ∧ y = 0 ∧ z = 0 := by
  have lo := minorBound a b c d e f x y z one two three
  rw [← matrix x y z] at lo
  have hi : (∑ i, (x*u i+y*v i+z*w i)^2) ≤
      (x^2+y^2+z^2) * (∑ i, ((u i-r i)^2+(v i-s i)^2+(w i-t i)^2)) := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [show x*u i+y*v i+z*w i = x*(u i-r i)+y*(v i-s i)+z*(w i-t i)
      by linarith [relation i]]
    exact sub_nonneg.mp (by
      convert add_nonneg (add_nonneg (sq_nonneg (x*(v i-s i)-y*(u i-r i)))
        (sq_nonneg (x*(w i-t i)-z*(u i-r i)))) (sq_nonneg (y*(w i-t i)-z*(v i-s i)))
        using 1
      ring)
  have hn : x^2+y^2+z^2 ≤ 0 := by
    by_contra! h
    have lt : 400 * (∑ i, ((u i-r i)^2+(v i-s i)^2+(w i-t i)^2)) < D^2 := by
      linarith only [error, sq_pos_of_pos pos]
    linarith only [lo, hi, mul_lt_mul_of_pos_left lt h]
  exact ⟨by nlinarith [sq_nonneg y, sq_nonneg z],
    by nlinarith [sq_nonneg x, sq_nonneg z], by nlinarith [sq_nonneg x, sq_nonneg y]⟩

assert_no_sorry minorBound
assert_no_sorry independentReadings
assert_no_sorry aperture
assert_no_sorry equalHistories
assert_no_sorry responses
assert_no_sorry radial
assert_no_sorry farther
assert_no_sorry twoOrigins
assert_no_sorry current
assert_no_sorry pooled
assert_no_sorry modular
assert_no_sorry velocityGram
end ReciprocalSeamV4.LoopPulse
