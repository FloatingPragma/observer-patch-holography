import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Finite implications for the stopped field comparison. The signed
incidences, allowed paths and phase calibration are separate receipts. -/
namespace ReciprocalSeamV4.FieldPositions

theorem channels (x y z : ℝ) :
    (x+y+z)^2 + (2*x)^2/2 + (2*y)^2/2 + (2*z)^2/2 =
    2*(x^2+y^2+z^2+(x+y+z)^2/2) := by ring

theorem separates (x y z : ℝ)
    (eq : x^2+y^2+z^2+(x+y+z)^2/2 = 0) : x=0 ∧ y=0 ∧ z=0 := by
  have h : x^2+y^2+z^2 ≤ 0 := by linarith [sq_nonneg (x+y+z)]
  have hx : x^2 ≤ 0 := by linarith [sq_nonneg y,sq_nonneg z]
  have hy : y^2 ≤ 0 := by linarith [sq_nonneg x,sq_nonneg z]
  have hz : z^2 ≤ 0 := by linarith [sq_nonneg x,sq_nonneg y]
  exact ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- A missing interference term gives a lower bound without conditioning
on the answer at A. Here m=x+y, f=m+2z, and x is the smaller target. -/
theorem monitor (m f x y z : ℝ) (mxy : m=x+y) (phase : f=m+2*z)
    (cs : z^2 ≤ x*y) : (m-f)^2 ≤ 4*m*x := by
  rw [phase,mxy]
  nlinarith [sq_nonneg x]

/-- The first response is independent of contact, with nonzero scale.
Dividing the second by the first removes sign and gain. -/
theorem residual (r s : ℝ) (delta : r-s=1/9) :
    r-(r+s+s+r)/4 = 1/18 ∧ s-(r+s+s+r)/4 = -(1/18) := by
  constructor <;> linarith

/-- The three early rows annihilate (1,1,-1,-1). -/
theorem invisible (u v w : ℝ) :
    (u+w)+(v-w)-(u-w)-(v+w)=0 := by ring

theorem later (a b c : ℝ) : a+b-b-c = a-c := by ring

/-- With step coefficients (a,b,b,c), the potential at a site is the
sum of the steps up to it. s is axial, z is the signed residual in
eighteenths, and h is the colour difference. -/
noncomputable def potential (a b c s z h : ℝ) : ℝ :=
  ((a+2*b+c)*s+(a-2*b+c)*z+2*(a-c)*(s*(4-s)+h)/4)/4

theorem quadratic (a b c : ℝ) :
    potential a b c 0 0 0 = 0 ∧
    potential a b c 1 1 1 = a ∧
    potential a b c 2 0 0 = a+b ∧
    potential a b c 3 (-1) 1 = a+2*b ∧
    potential a b c 4 0 0 = a+2*b+c := by
  unfold potential
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> ring

/-- Twice the midpoint depth difference survives arbitrarily small
nonzero changes of the relative unit. -/
theorem split (t : ℝ) : ((t+0)/2-(0+(-t))/2) = t := by ring

/-- Determinant of CA, AB, BD in planar axes u=(1,0), v=(p,q)
and height unit t. -/
theorem volume (p q t : ℝ) :
    (-(1+p))*(0*(-2*t)-t*q) -
    (-q)*(1*(-2*t)-t*(1+p)) = -(2*q*t) := by ring

assert_no_sorry channels
assert_no_sorry separates
assert_no_sorry monitor
assert_no_sorry residual
assert_no_sorry invisible
assert_no_sorry later
assert_no_sorry quadratic
assert_no_sorry split
assert_no_sorry volume
end ReciprocalSeamV4.FieldPositions
