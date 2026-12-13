import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.WeakTurn
set_option autoImplicit false

/-- Integer certificates for the real and imaginary numerators, common
denominator D and work numerator n. Append a free wait then w turns. -/
theorem propagate (a b D n w : ℤ) (h : a^2+5*b^2=D*n) :
    (2*a-5*b+3*D*w)^2+5*(a+2*b)^2 =
      (3*D)*(3*n+2*w*(2*a-5*b)+3*D*w^2) := by
  linear_combination 9 * h

theorem impossible (a b D : ℤ) (res : D%5=2 ∨ D%5=3)
    (unit : a^2+5*b^2=D) : False := by
  have h : (a%5)^2%5=D%5 := by
    rw [← unit, Int.add_emod, pow_two, pow_two, Int.mul_emod a a]
    simp
  have hr : a%5=0 ∨ a%5=1 ∨ a%5=2 ∨ a%5=3 ∨ a%5=4 := by omega
  rcases hr with k|k|k|k|k <;> rw [k] at h <;> norm_num at h <;> omega

theorem odd (j : ℕ) : (3:ℤ)^(2*j+1)%5=2 ∨ (3:ℤ)^(2*j+1)%5=3 := by
  induction j with
  | zero => right; rfl
  | succ j ih =>
    rw [show 2*(j+1)+1=2*j+1+2 by omega, pow_add, Int.mul_emod]
    rcases ih with h | h
    · right; rw [h]; rfl
    · left; rw [h]; rfl

noncomputable def q (x y : ℝ) := ((y-x)^2+5*x^2)/18

theorem chart (x y : ℝ) :
    (x-y/6)^2+5*(-y/6)^2=3*q x y ∧
    ((x+y)/3-(y-2*x)/6)=(2*(x-y/6)-5*(-y/6))/3 ∧
    -(y-2*x)/6=((x-y/6)+2*(-y/6))/3 := by
  unfold q
  exact ⟨by ring,by ring,by ring⟩

theorem shrink (a b : ℝ) :
    let u := (2*a-5*b)/3
    let v := (a+2*b)/3
    ((2*u-5*v)/3-u+a = u/3) ∧ ((u+2*v)/3-v+b = v/3) := by
  dsimp
  constructor <;> ring

theorem tickets (x y : ℝ) :
    let u := (x+y)/3
    let v := y-2*x
    let a := (u+v)/3
    let b := v-2*u
    (9*x^2+2*u^2+9*a^2)/20=9*q x y/5 ∧
    (9*x*y+2*u*v+9*a*b)/20=9*q x y/5 ∧
    (9*y^2+2*v^2+9*b^2)/20=54*q x y/5 := by
  unfold q
  dsimp
  exact ⟨by ring, by ring, by ring⟩

/-- Four probabilities of a geometric count with a compound Poisson
addition. r is the tail ratio, a is its Poisson mean and z=exp(-a).
Their sum and the derivative of the tail use no infinite count. -/
theorem tail (r a z : ℝ) :
    let t := 1-r
    t*z*(1+(r+t*a)+(r^2+2*r*t*a+t^2*a^2/2)-
       (t+2*r*t+t^2*a)) =
    t*z*(3*r^2+3*r*t*a+t^2*a^2/2) := by
  dsimp
  ring

assert_no_sorry propagate
assert_no_sorry impossible
assert_no_sorry odd
assert_no_sorry chart
assert_no_sorry shrink
assert_no_sorry tickets
assert_no_sorry tail

/-- The double-aperture bulk rule forces more signal in the outer region.
    Both scores use one unit of excess oscillator occupation. -/
theorem missing_outer (n p theta s t : ℝ) (hn : 2 ≤ n)
    (hp : 3.14 ≤ p) (ht : 0.84 ≤ theta) (hs : 2.46 ≤ s)
    (h : 2*t-s=3*p*theta*n/2) : 1.27 < t-3.91 := by
  have ha : 3.14*0.84 ≤ p*theta :=
    mul_le_mul hp ht (by norm_num) (by linarith)
  have hb := mul_le_mul ha hn (by norm_num : (0:ℝ) ≤ 2) (by linarith : 0 ≤ p*theta)
  linarith

/-- A positive bulk response cannot be stationary against a boundary
    read wholly from the undisturbed exterior records. -/
theorem balance (s a g k : ℝ) (hk : 0 < k) (_hg : 0 < g)
    (hs : 2.46*k ≤ s) (ha : a=0) :
    2.46*k ≤ s + a/(4*g) ∧ 0 < s + a/(4*g) := by
  rw [ha, zero_div, add_zero]
  exact ⟨hs, by linarith⟩

assert_no_sorry missing_outer
assert_no_sorry balance
end ReciprocalSeam.WeakTurn
