import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
Two projections of the Einstein residual on one observer tetrad.
The measured regional hypotheses, metric and ray interpretation are separate.
-/
namespace ReciprocalSeam.Six
set_option autoImplicit false
noncomputable section

structure Form where
  tt : ℝ
  xx : ℝ
  yy : ℝ
  zz : ℝ
  tx : ℝ
  ty : ℝ
  tz : ℝ
  xy : ℝ
  xz : ℝ
  yz : ℝ

def q (X : Form) (t x y z : ℝ) : ℝ :=
  X.tt*t^2 + X.xx*x^2 + X.yy*y^2 + X.zz*z^2 +
  2*(X.tx*t*x + X.ty*t*y + X.tz*t*z + X.xy*x*y + X.xz*x*z + X.yz*y*z)

def rest (X : Form) := q X 1 0 0 0
def axial (X : Form) (r : ℝ) := (q X 2 0 0 r + q X 2 0 0 (-r))/2
def plane (X : Form) (r : ℝ) :=
  (q X 2 r 0 0 + q X 2 (-r/2) (3/2) 0 + q X 2 (-r/2) (-3/2) 0)/3

/-- Unit spatial lengths squared for all five boosts are 3. -/
theorem lengths (r : ℝ) (hr : r^2 = 3) :
    -(2:ℝ)^2 + r^2 = -1 ∧ -(2:ℝ)^2 + (-r)^2 = -1 ∧
    -(2:ℝ)^2 + (-r/2)^2 + (3/2)^2 = -1 ∧
    -(2:ℝ)^2 + (-r/2)^2 + (-3/2)^2 = -1 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem contractions (X : Form) (r : ℝ) (hr : r^2 = 3) :
    rest X = X.tt ∧ axial X r = 4*X.tt + 3*X.zz ∧
    plane X r = 4*X.tt + 3*(X.xx + X.yy)/2 := by
  unfold rest axial plane q
  refine ⟨?_, ?_, ?_⟩
  · ring
  · linear_combination X.zz * hr
  · linear_combination (X.xx/2) * hr

def lapse (d a b : ℝ) := (a + 2*b)/6 - 3*d/2
def optical (d a : ℝ) := (a-d)/3

/-- Time-time trace reversal and the mean of the two null contractions. -/
theorem decoder (X : Form) (r : ℝ) (hr : r^2 = 3) :
    lapse (rest X) (axial X r) (plane X r) = (X.tt+X.xx+X.yy+X.zz)/2 ∧
    optical (rest X) (axial X r) = (q X 1 0 0 1 + q X 1 0 0 (-1))/2 ∧
    optical (rest X) (axial X r) - 2*lapse (rest X) (axial X r) (plane X r)
      = -(X.xx + X.yy) := by
  obtain ⟨hd, ha, hb⟩ := contractions X r hr
  rw [hd, ha, hb]
  unfold lapse optical q
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- Retaining the difference resolves the current for a single sense as well. -/
theorem directed (X : Form) (r : ℝ) (hr : r^2 = 3) :
    optical (rest X) (axial X r) +
      r*(q X 2 0 0 r - q X 2 0 0 (-r))/12 = q X 1 0 0 1 ∧
    optical (rest X) (axial X r) -
      r*(q X 2 0 0 r - q X 2 0 0 (-r))/12 = q X 1 0 0 (-1) := by
  obtain ⟨hd, ha, _⟩ := contractions X r hr
  rw [hd, ha]
  unfold optical q
  constructor
  · linear_combination (2*X.tz/3) * hr
  · linear_combination (-2*X.tz/3) * hr

theorem directedBound (d p m r e : ℝ) (hr : r^2 = 3)
    (hd : |d| ≤ e) (hp : |p| ≤ e) (hm : |m| ≤ e) :
    |optical d ((p+m)/2) + r*(p-m)/12| ≤ 2*e/3 := by
  have plus : 0 ≤ 2+r := by nlinarith [sq_nonneg (r+2)]
  have minus : 0 ≤ 2-r := by nlinarith [sq_nonneg (r-2)]
  obtain ⟨h₁, h₂⟩ := abs_le.mp hd
  obtain ⟨h₃, h₄⟩ := abs_le.mp hp
  obtain ⟨h₅, h₆⟩ := abs_le.mp hm
  unfold optical
  apply abs_le.mpr
  constructor
  · linarith only [h₂, mul_le_mul_of_nonneg_left h₃ plus, mul_le_mul_of_nonneg_left h₅ minus]
  · linarith only [h₁, mul_le_mul_of_nonneg_left h₄ plus, mul_le_mul_of_nonneg_left h₆ minus]

/-- Signature (-,+,+,+). G = Ric - scalar*g/2. In particular the lapse
    residual includes +Λ, while the two-way optical one has no Λ term. -/
theorem signs (tt xx yy zz ρ px py pz Λ κ : ℝ) :
    let R := -tt + xx + yy + zz
    let a := tt + R/2 - Λ - κ*ρ
    let b := xx - R/2 + Λ - κ*px
    let c := yy - R/2 + Λ - κ*py
    let d := zz - R/2 + Λ - κ*pz
    (a+b+c+d)/2 = tt + Λ - κ*(ρ+px+py+pz)/2 ∧
    a+d = tt + zz - κ*(ρ+pz) := by
  dsimp
  constructor <;> ring

/-- X(u,u)=g-Λ-κ*t for a unit timelike u, with ηκ=2π. -/
theorem regional (s a g t Λ η κ C eb ea es : ℝ)
    (hη : 0 < η) (hC : 0 < C)
    (bulk : |s - η*κ*C*t| ≤ eb)
    (area : |a + C*(g-Λ)| ≤ ea)
    (stationary : |s + η*a| ≤ es) :
    |g-Λ-κ*t| ≤ (eb+η*ea+es)/(η*C) := by
  obtain ⟨hb, hB⟩ := abs_le.mp bulk
  obtain ⟨ha, hA⟩ := abs_le.mp area
  obtain ⟨hs, hS⟩ := abs_le.mp stationary
  apply (le_div_iff₀ (mul_pos hη hC)).mpr
  rw [← abs_of_pos (mul_pos hη hC), ← abs_mul]
  apply abs_le.mpr
  constructor
  · linarith only [hb, mul_le_mul_of_nonneg_left ha hη.le, hS]
  · linarith only [hB, mul_le_mul_of_nonneg_left hA hη.le, hs]

theorem means (u v w x y e : ℝ) (hu : |u| ≤ e) (hv : |v| ≤ e)
    (hw : |w| ≤ e) (hx : |x| ≤ e) (hy : |y| ≤ e) :
    |(u+v)/2| ≤ e ∧ |(w+x+y)/3| ≤ e := by
  obtain ⟨h₁, h₂⟩ := abs_le.mp hu
  obtain ⟨h₃, h₄⟩ := abs_le.mp hv
  obtain ⟨h₅, h₆⟩ := abs_le.mp hw
  obtain ⟨h₇, h₈⟩ := abs_le.mp hx
  obtain ⟨h₉, h₀⟩ := abs_le.mp hy
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

theorem bounds (d a b e : ℝ) (hd : |d| ≤ e) (ha : |a| ≤ e) (hb : |b| ≤ e) :
    |lapse d a b| ≤ 2*e ∧ |optical d a| ≤ 2*e/3 ∧
    |optical d a - 2*lapse d a b| ≤ 10*e/3 := by
  obtain ⟨h₁, h₂⟩ := abs_le.mp hd
  obtain ⟨h₃, h₄⟩ := abs_le.mp ha
  obtain ⟨h₅, h₆⟩ := abs_le.mp hb
  unfold lapse optical
  refine ⟨?_, ?_, ?_⟩ <;> apply abs_le.mpr <;> constructor <;> linarith

/-- The common witness diag(-1,5/3,5/3,5/3) at any admitted Lorentz factor. -/
theorem witness (γ x y z : ℝ) (unit : γ^2 - (x^2+y^2+z^2) = 1)
    (lo : 1 ≤ γ) (hi : γ ≤ 2) :
    |-(γ^2) + 5*(x^2+y^2+z^2)/3| ≤ 1 := by
  apply abs_le.mpr
  constructor <;> nlinarith

theorem attain :
    lapse (-1) 1 1 = 2 ∧ optical (-1) 1 = 2/3 ∧
    optical (-1) 1 - 2*lapse (-1) 1 1 = -10/3 := by
  unfold lapse optical
  refine ⟨?_, ?_, ?_⟩ <;> ring

assert_no_sorry lengths
assert_no_sorry contractions
assert_no_sorry decoder
assert_no_sorry directed
assert_no_sorry directedBound
assert_no_sorry signs
assert_no_sorry regional
assert_no_sorry means
assert_no_sorry bounds
assert_no_sorry witness
assert_no_sorry attain
end
end ReciprocalSeam.Six
