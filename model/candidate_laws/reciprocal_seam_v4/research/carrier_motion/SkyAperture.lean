import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Passive angular filters on the PV response, in first-increment units. -/
namespace ReciprocalSeamV4.SkyAperture

/-- The commutator with a real diagonal matrix vanishes off the diagonal
only if the corresponding entry vanishes at distinct eigenvalues. -/
theorem offDiagonal (x y c : ℝ) (ne : x ≠ y) (eq : x*c=c*y) : c=0 := by
  have h : (x-y)*c=0 := by linear_combination eq
  exact (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr ne)

/-- A self-adjoint diagonal entry has zero imaginary part. -/
theorem diagonal (y : ℝ) (hy : y = -y) : y=0 := by linarith

/-- The phase perturbation and unmodelled contribution cannot repair
a real cross-response for a translated test of equal norm. -/
theorem realGate (A e l : ℝ) (pos : 0<A) (drift : e ≤ A/10)
    (leak : l ≤ A/10) : e+l < 61*A/100 := by linarith

/-- Cauchy on the local residual. V is the square of the imaginary norm. -/
theorem imaginaryCost (A W T V : ℝ) (pos : 0<A) (w : 91*A/100 ≤ W)
    (t : 719*A/1000 ≤ T) (cauchy : (4*W+5*T)^2 ≤ (3292/100)*V) :
    (7235*A/1000)^2 ≤ (3292/100)*V := by
  have h : 7235*A/1000 ≤ 4*W+5*T := by linarith
  have s : 0 ≤ (4*W+5*T)-(7235*A/1000) := by linarith
  have a : 0 ≤ (4*W+5*T)+(7235*A/1000) := by linarith
  nlinarith only [mul_nonneg s a, cauchy]

/-- With P, W and T. U is the square of the real norm. -/
theorem threeSites (A U V : ℝ) (pos : 0<A) (gain : U+V ≤ A)
    (p : A^2/2 ≤ U) (v : (7235*A/1000)^2 ≤ (3292/100)*V) :
    A < 48/100 := by
  by_contra! h
  nlinarith only [p,v,gain,mul_le_mul_of_nonneg_left h pos.le,pos]

/-- An additional, coplanar receiver reads the cosine. -/
theorem fourSites (A X U V : ℝ) (pos : 0<A) (gain : U+V ≤ A)
    (x : 8*A/10 ≤ X) (px : A^2/2 + 2*X^2/3 ≤ U)
    (v : (7235*A/1000)^2 ≤ (3292/100)*V) :
    A < 4/10 := by
  have h : 0 ≤ X-8*A/10 := by linarith
  have hp : 0 ≤ X+8*A/10 := by linarith
  by_contra! h'
  nlinarith only [px,v,gain,mul_nonneg h hp,mul_le_mul_of_nonneg_left h' pos.le,pos]

/-- On the held triangle the two sine readings cannot have the same sign. -/
theorem triangle (W T : ℝ) (face : 2*T+W=0) : W*T ≤ 0 := by
  nlinarith only [sq_nonneg T,congrArg (fun x => x*T) face]

/-- Cross quadrature of a two-frequency mixture.
Here c and s are the cosine and sine of the relative phase. -/
theorem beat (a b p q c s : ℝ) :
    b*s*(p+q*c)-(a+b*c)*q*s = (b*p-a*q)*s := by ring

assert_no_sorry offDiagonal
assert_no_sorry diagonal
assert_no_sorry realGate
assert_no_sorry imaginaryCost
assert_no_sorry threeSites
assert_no_sorry fourSites
assert_no_sorry triangle
assert_no_sorry beat

end ReciprocalSeamV4.SkyAperture
