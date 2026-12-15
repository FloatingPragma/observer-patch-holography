import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Shannon entropy of the two measured response channels and a third
outcome. The inverse-response reference is a supplied preparation.
No claim about proper volume, field stress or edge multiplicities. -/
namespace ReciprocalSeam.FrameEntropy
open Real
noncomputable section

def term (x v t : ℝ) := -(x+t*v) * log (x+t*v)

theorem termSlope (x v : ℝ) (hx : 0 < x) :
    HasDerivAt (term x v) (-v * (log x + 1)) 0 := by
  have h : HasDerivAt (fun t : ℝ => x+t*v) v 0 := by
    simpa using (((hasDerivAt_id' (0 : ℝ)).mul_const v).const_add x)
  have k := h.neg.mul (h.log (by simpa using hx.ne'))
  simp only [Pi.neg_apply, zero_mul, add_zero] at k
  convert k using 1
  field_simp
  ring

def slope (a b : ℝ) := (log b - log a) / (b-a)
def weightTerm (a b x w : ℝ) := log w - log x - slope a b * a

/-- The measured reference minimizes action divided by the determinant
square root at a*x = b*y. The logarithmic conversion is then fixed. -/
theorem gap (a b x y : ℝ) (ha : 0 < a) (hab : a < b)
    (hx : 0 < x) (hy : 0 < y) (h : a*x = b*y) :
    slope a b * (b-a) = log x - log y := by
  have hb := ha.trans hab
  have l := congrArg log h
  rw [log_mul ha.ne' hx.ne', log_mul hb.ne' hy.ne'] at l
  unfold slope
  rw [div_mul_cancel₀ _ (sub_pos.mpr hab).ne']
  linarith

/-- The central weight is observable. Forgetting it loses a term for
changes with u+v ≠ 0. The two coordinates are in the response eigenbasis. -/
theorem firstLaw (a b x y w u v : ℝ) (ha : 0 < a) (hab : a < b)
    (hx : 0 < x) (hy : 0 < y) (hw : 0 < w) (h : a*x = b*y) :
    HasDerivAt (fun t => term x u t + term y v t + term w (-(u+v)) t)
      (slope a b * (a*u+b*v) + weightTerm a b x w * (u+v)) 0 := by
  have g := congrArg (fun r => r*v) (gap a b x y ha hab hx hy h)
  have k := ((termSlope x u hx).add (termSlope y v hy)).add
    (termSlope w (-(u+v)) hw)
  unfold weightTerm
  convert k using 1
  linarith only [g]

/-- Two directions separate a genuine common conversion from a fit
on a line. A pure conversion must have zero weight coefficient. -/
theorem unique (a b c β t : ℝ) (hab : a < b)
    (first : β*a + c = t*a) (second : β*b + c = t*b) :
    t = β ∧ c = 0 := by
  have e : (t-β)*(b-a) = 0 := by linarith
  have f := sub_eq_zero.mp ((mul_eq_zero.mp e).resolve_right (sub_pos.mpr hab).ne')
  rw [f] at first
  exact ⟨f, by linarith⟩

/-- A detector aligned with the lower price on a fraction q of the
larger spectral component has a directly measurable excess over minimum. -/
theorem alignment (a b x y q : ℝ) :
    a*(q*x+(1-q)*y) + b*((1-q)*x+q*y) - (a*x+b*y) = (b-a)*(x-y)*(1-q) := by
  ring

assert_no_sorry alignment
assert_no_sorry termSlope
assert_no_sorry gap
assert_no_sorry firstLaw
assert_no_sorry unique
end
end ReciprocalSeam.FrameEntropy
