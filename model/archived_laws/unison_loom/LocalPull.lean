import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite reduction for a first variation about a static de Sitter patch.
The linked paper and GRAVITY.md specify the geometric hypotheses. All quantities
here are scalars. The hypotheses are not measurements made by this file. -/
namespace Loom.LocalPull
noncomputable section

/-- n and m are two different reference lapse factors. -/
def extract (n m a b : ℝ) := (n*b - m*a)/(n-m)

theorem two_rims (n m E B : ℝ) (hne : n ≠ m) :
    extract n m (E-n*B) (E-m*B) = E := by
  unfold extract
  field_simp [sub_ne_zero.mpr hne]
  ring

/-- For one sample the unknown second moment can hide a mass change. -/
theorem one_rim (n E B d : ℝ) :
    (E+n*d)-n*(B+d) = E-n*B := by ring

/-- d1,d2 compare source moments with the same weighted rim losses.
Their contrast removes both unknown second moments. -/
theorem rim_residual (n m E B μ J η d1 d2 : ℝ)
    (hne : n ≠ m)
    (ha : d1 = (E-n*B)-4*η*(μ-n*J))
    (hb : d2 = (E-m*B)-4*η*(μ-m*J)) :
    extract n m d1 d2 = E - 4*η*μ := by
  rw [ha,hb]
  unfold extract
  field_simp [sub_ne_zero.mpr hne]
  ring

/-- f is the variation in the inverse radial metric coefficient at R.
P is the variation in R² times radial Einstein pressure.
g is the extra inward acceleration of a radial release. -/
theorem release (R μ f P g : ℝ)
    (space : R*f = -2*μ)
    (radial : P = f+2*R*g) :
    2*R^2*g = 2*μ + R*P := by
  linear_combination -space - R*radial

/-- One rest measurement cannot fix the radial pressure. -/
theorem same_rest (u P t d : ℝ) :
    (1+t)*u + t*(P+d) = (1+t)*u+t*P+t*d := by ring

/-- u and v are the two scaled frame residuals, t = sinh²(rapidity).
This identity retains both source and pressure errors. -/
theorem budget (R μ f P g E η D u v t : ℝ)
    (space : R*f = -2*μ)
    (radial : P = f+2*R*g)
    (source : D = E - 4*η*μ)
    (frame : v = (1+t)*u+t*P) :
    4*η*R^2*t*g = t*(E-D)+2*η*R*(v-(1+t)*u) := by
  rw [source,frame]
  linear_combination 2*η*t * (release R μ f P g space radial)

/-- The one-sided joint margin is necessary and sufficient for inward excess. -/
theorem inward (R μ f P g E η D u v t : ℝ)
    (hr : 0 < R) (he : 0 < η) (ht : 0 < t)
    (space : R*f = -2*μ)
    (radial : P = f+2*R*g)
    (source : D = E - 4*η*μ)
    (frame : v = (1+t)*u+t*P) :
    0 < g ↔ t*D + 2*η*R*((1+t)*u-v) < t*E := by
  have h := budget R μ f P g E η D u v t space radial source frame
  have hh : 0 < 4*η*R^2*t := by positivity
  rw [← mul_pos_iff_of_pos_left hh, h]
  constructor <;> intro hq <;> linarith

/-- A lower bound for the pull from an upper bound on the two deficits.
The bounds need not be symmetric. -/
theorem lower (R μ f P g E η D u v t d e : ℝ)
    (hr : 0 < R) (he : 0 < η) (ht : 0 < t)
    (space : R*f = -2*μ)
    (radial : P = f+2*R*g)
    (source : D = E - 4*η*μ)
    (frame : v = (1+t)*u+t*P)
    (hs : D ≤ d) (hp : (1+t)*u-v ≤ e) :
    (t*(E-d)-2*η*R*e)/(4*η*R^2*t) ≤ g := by
  have h := budget R μ f P g E η D u v t space radial source frame
  apply (div_le_iff₀ (by positivity : 0 < 4*η*R^2*t)).2
  have a := mul_le_mul_of_nonneg_left hs ht.le
  have b := mul_le_mul_of_nonneg_left hp (by positivity : 0 ≤ 2*η*R)
  linarith

assert_no_sorry two_rims
assert_no_sorry one_rim
assert_no_sorry rim_residual
assert_no_sorry release
assert_no_sorry same_rest
assert_no_sorry budget
assert_no_sorry inward
assert_no_sorry lower
end
end Loom.LocalPull
