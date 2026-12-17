import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for records of two independent launches.
The integer word expansion, pilot data and errors are tested separately. -/

namespace ReciprocalSeamV4.CollisionSpace

/-- Each alternating outcome has the same two signed amplitudes. -/
theorem alternating (p : ℝ) :
    2 * (1/32 + 1/32 - 2*p/32) = (1-p)/8 := by ring

/-- x and y are twice the two quadratures. z is a difference of passes. -/
theorem gram (x y z a b c : ℝ) :
    let prob := (1 - ((1+z)*(1+c)/4 + (1-z)*(1-c)/4 + (x*a+y*b)/2))/8
    1 - 16*prob = x*a + y*b + z*c := by
  dsimp
  ring

theorem chord (x y z a b c : ℝ) :
    2*(1-(x*a+y*b+z*c)) - (1-(x^2+y^2+z^2)) - (1-(a^2+b^2+c^2)) =
    (x-a)^2 + (y-b)^2 + (z-c)^2 := by ring

/-- Three pure probes recover three coordinates. -/
theorem recover (x y z t p q r : ℝ) (ht : t ≠ 0) (hp : 1-16*p=x)
    (hq : 1-16*q=z) (hr : 1-16*r=(x+z)/2+t*y) :
    x=1-16*p ∧ y=(1-16*r-(1-16*p+1-16*q)/2)/t ∧ z=1-16*q := by
  refine ⟨hp.symm, ?_, hq.symm⟩
  apply (eq_div_iff ht).2
  linarith

/-- Two private answers give homogeneous coordinates inside the ball. -/
theorem inside (a b x y : ℝ) :
    (a+b)^2 - ((2*x)^2 + (2*y)^2 + (a-b)^2) =
      4*(a*b-x^2-y^2) := by ring

theorem fromHalfSpace (x y h s : ℝ)
    (hs : s = (x+1)^2 + y^2 + h^2 + 1) :
    s^2 - ((2*(x+1))^2 + (2*y)^2 + (s-2)^2) = 4*h^2 := by
  rw [hs]
  ring

theorem toHalfSpace (x y z h : ℝ) (hz : z < 1)
    (hh : h^2=1-(x^2+y^2+z^2)) :
    (x/(1-z))^2 + (y/(1-z))^2 + (h/(1-z))^2 + 1 = 2/(1-z) := by
  have hn := (sub_pos.mpr hz).ne'
  field_simp
  nlinarith

/-- Transmission t on one private answer scales the indefinite product
by t squared. This applies on both arms of the same receiver. -/
theorem commonFilter (t m x y z n a b c : ℝ) :
    let A := (1+t^2)/2
    let B := (t^2-1)/2
    (A*m+B*z)*(A*n+B*c) - (t*x)*(t*a) - (t*y)*(t*b) -
      (B*m+A*z)*(B*n+A*c) = t^2*(m*n-x*a-y*b-z*c) := by
  dsimp
  ring

theorem normalised (t p q r : ℝ) (ht : t ≠ 0) :
    (t^2*p)^2/((t^2*q)*(t^2*r)) = p^2/(q*r) := by
  rw [mul_pow, mul_mul_mul_comm, ← sq (t^2)]
  exact mul_div_mul_left _ _ (pow_ne_zero _ (pow_ne_zero _ ht))

/-- A velocity inferred on the other instrument must use both endpoints. -/
theorem difference (x y m n d : ℝ) (hm : m ≠ 0) (hn : n ≠ 0) (hd : d ≠ 0) :
    (y/n-x/m)/d = (y*m-x*n)/(d*m*n) := by
  field_simp

/-- The first scaling at which one angular reading ties. -/
theorem threshold (a b c u : ℝ) (hu : u^2=b^2-a*c) (h : b+u ≠ 0) :
    a - 2*b*(a/(b+u)) + c*(a/(b+u))^2 = 0 := by
  field_simp
  nlinarith [congrArg (fun v : ℝ => a*v) hu]

theorem sixth (k : ℝ) :
    (3/160 : ℝ) ≥ k * (9/320) ↔ k ≤ 2/3 := by constructor <;> intro <;> linarith

/-- For any proposed positive late gain a full-rank launch can violate
the order. Choose the positive complement of the E weight below k/6. -/
theorem noUniformGain (k e : ℝ) (hk : 0 < k) (he : 0 < e) (h : 6*e < k) :
    3*e < k*(2*e+1/2) := by
  nlinarith [mul_pos hk he]

assert_no_sorry alternating
assert_no_sorry gram
assert_no_sorry chord
assert_no_sorry recover
assert_no_sorry inside
assert_no_sorry fromHalfSpace
assert_no_sorry toHalfSpace
assert_no_sorry commonFilter
assert_no_sorry normalised
assert_no_sorry difference
assert_no_sorry threshold
assert_no_sorry sixth
assert_no_sorry noUniformGain

end ReciprocalSeamV4.CollisionSpace
