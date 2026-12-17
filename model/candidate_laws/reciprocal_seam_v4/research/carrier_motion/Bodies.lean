import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Two distinct moving tags on the Level 2 path. The release, measured
    signed pilots and positive terminal probabilities are external inputs. -/
namespace ReciprocalSeamV4.Bodies

def cut (e : ℤ) : ℤ := if e = 1 then 1 else if e = -3 then -1 else 0

/-- A left-hand colour contributes +1 and a left-hand lower contributes -3.
The coefficient of a link in the vector from colour to lower follows. -/
theorem separate (a b : ℤ) (ha : a = 0 ∨ a = 1) (hb : b = 0 ∨ b = 1) :
    cut (a - 3*b) = (1-b) - (1-a) := by
  rcases ha with ha | ha <;> rcases hb with hb | hb <;> rw [ha, hb] <;> decide

/-- Apply once per signed channel. Every shared origin term cancels. -/
theorem difference (o u v w z a b c d e f g h : ℝ) :
    (a-e)*u+(b-f)*v+(c-g)*w+(d-h)*z =
    (o+(1-e)*u+(1-f)*v+(1-g)*w+(1-h)*z) -
    (o+(1-a)*u+(1-b)*v+(1-c)*w+(1-d)*z) := by ring

def gram (p q r x y z : ℝ) : ℝ :=
  p*q*r+2*x*y*z-p*z^2-q*y^2-r*x^2

/-- Arguments are squared ranges from the origin, then squared mutual
ranges in order 12, 13, 23. -/
noncomputable def volumeSq (p q r s t u : ℝ) : ℝ :=
  gram p q r ((p+q-s)/2) ((p+r-t)/2) ((q+r-u)/2)

/-- With the lower stationary at the terminal reading use AB, AC, AD.
With the colour stationary use ED, EC, EB. The six joint displacements
are in two complementary coordinate subspaces. -/
theorem both (c : ℝ) (hc : 5*c^2=1) (hp : 0<c) :
    let a := (1+c)/2
    let v := (1-c)/40
    volumeSq 1 (1+3*a) (1+5*a) a (3*a) a = v ∧
    volumeSq 1 (1+a) (1+a) a (3*a) a = v ∧ 0 < v := by
  dsimp
  unfold volumeSq gram
  constructor
  · linear_combination (-(3+2*c)/80)*hc
  constructor
  · linear_combination (-(3+2*c)/80)*hc
  nlinarith

/-- Same individual distributions for the two tags. The joint range
measurement separates the two pairings by one squared unit. -/
theorem pairing (a : ℝ) :
    ((1+3*a)+(1+a))/2 - (3*a+a)/2 = 1 := by ring

/-- Only the launch with the colour at B can yield -3 on BC at visit
three. In the first mixture the lower has to cross twice. In the second
it must stay at C during the second visit. -/
theorem third (p q : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1/2) (hq : 499/1000 < q) :
    62/1000 < (1-p)*q/2 - p^2*q/2 := by
  have hx : 0 ≤ 1-p-p^2-1/4 := by nlinarith
  have hy : 0 ≤ q := by linarith
  nlinarith [mul_nonneg hx hy]

assert_no_sorry separate
assert_no_sorry difference
assert_no_sorry both
assert_no_sorry pairing
assert_no_sorry third

end ReciprocalSeamV4.Bodies
