import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Extracting the cosine response from signed registered electric changes.
No assumption about a chart or a sky position enters this identity. -/
namespace ReciprocalSeamV4.SkySignal

theorem electric (em₂ em e ep gm g gp d : ℝ)
    (before : em - em₂ = -(d/3) * gm)
    (_here : e - em = -(d/3) * g)
    (after : ep - e = -(d/3) * gp) :
    9*(2*((e+em)/2) - (em+em₂)/2 - (ep+e)/2) = d * (3*(gp-gm)/2) := by
  linear_combination 9/2 * before - 9/2 * after

theorem blur (u v w k : ℝ) (step : u+w = 2*(1-k/18)*v) :
    (u+2*v+w)/4 = (1-k/36)*v := by
  linear_combination step / 4

/-- At order two, the electrical filter requires only three positive lags.
The earlier sample and the launch difference at the receiver vanish. -/
theorem threeWrites (x y z : ℝ) :
    let a := x/2
    let b := (x+y)/2
    let c := (y+z)/2
    (6*(9*(-2*a)) + 8*(9*(2*a-b)) + 2*(9*(2*b-a-c)))/16 =
      -(9/16)*(x+3*y+z) := by
  dsimp
  ring

/-- Mode response with the weight included in the initial impulse. -/
theorem threeModes (x y z k d : ℝ) (first : 9*x= -d)
    (second : 9*(y-2*x)= -d-k*x) (third : 9*(z-2*y+x)= -d-k*y) :
    -(9/16)*(x+3*y+z)=(1-k/36)^2*d := by
  have hx : x= -d/9 := by linarith
  rw [hx] at second third ⊢
  have hy : y= -d/3+k*d/81 := by linarith
  rw [hy] at third ⊢
  linarith

theorem holdout (x y z : ℝ) (quiet : x+y+z=0) : -(x+y)=z := by
  linarith

/-- A self calibration divides out the power of the mesh and the pulse gain. -/
theorem ratio (p q r s d c : ℝ) (h : p = s * d * c) (k : q = s * r) :
    r * p = q * (d * c) := by
  rw [h,k]
  ring

/-- The signed calibrated pulse still costs precision. -/
theorem penalty (b w d u v : ℝ) (h : b^2 * w = d^2)
    (hn : 0 ≤ w) (hu : u^2 ≤ b^2 * v^2) :
    u^2 * w ≤ (d * v)^2 := by
  calc
    u^2 * w ≤ (b^2 * v^2) * w := mul_le_mul_of_nonneg_right hu hn
    _ = (d * v)^2 := by rw [mul_pow, ← h]; ring

/-- Finite normalization of the aligned row for mesh 1/(mN)².
The coefficient u is the leading response per unit direction. -/
theorem axial (m n u : ℝ) (hm : m ≠ 0) (hn : n ≠ 0) :
    2*m*(3/2)*(u/(m*n))=3*u/n ∧
    2*m*(9/4)*(u/(m*n))^2=(9*u^2)/(2*m*n^2) := by
  constructor <;> field_simp
  ring

/-- Weighting N² patches, with angular mean c, cancels the N factors.
The squared shifts are bounded independently of the number of bearings. -/
theorem polar (n u c p : ℝ) (hn : n ≠ 0) (hp : p ≠ 0) :
    n^2*(1/(2*p*n))*(3*u/n)*c=3*u*c/(2*p) ∧
    n^2*(3*u/n)^2=(3*u)^2 := by
  constructor <;> field_simp

assert_no_sorry axial
assert_no_sorry polar
assert_no_sorry threeWrites
assert_no_sorry threeModes
assert_no_sorry electric
assert_no_sorry blur
assert_no_sorry holdout
assert_no_sorry ratio
assert_no_sorry penalty
end ReciprocalSeamV4.SkySignal
