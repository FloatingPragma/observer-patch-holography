import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Finite implications for the three measured traces. The differentiated
likelihood, support enclosures and geometric dictionary are separate inputs. -/
namespace Loom.Polarity

/-- Contribution of one matrix entry in the Gauss equation. -/
theorem term (m a b : ℝ) :
    (a*b)^2/4-(m-a*b/2)^2=m*(a*b-m) := by ring

/-- Independence makes the cross contribution zero. -/
theorem product (a b : ℝ) : (a*b)^2/4-(a*b-a*b/2)^2=0 := by ring

/-- A common random polarity with mean x. Scale each even amplitude to one.
The odd shifts of the two receivers have slopes a and b. -/
theorem shared (a b x : ℝ) :
    1*(1*1-1) + (x*b)*(1*(x*b)-(x*b)) + (x*a)*((x*a)*1-(x*a)) +
    (a*b)*((x*a)*(x*b)-(a*b)) = -(1-x^2)*a^2*b^2 := by ring

theorem negative {a b x K : ℝ} (ha : a ≠ 0) (hb : b ≠ 0) (hx : x^2<1)
    (eq : K*(1+x^2*a^2)*(1+x^2*b^2)= -(1-x^2)*a^2*b^2) : K<0 := by
  by_contra! h
  have hp : 0 ≤ K*(1+x^2*a^2)*(1+x^2*b^2) := by positivity
  have hq : 0 < (1-x^2)*a^2*b^2 := by
    have h' : 0 < 1-x^2 := by linarith
    positivity
  linarith

/-- One conditional electric sector with kinetic norm 1/6.
The two allowed gains differ by d. -/
theorem energy (p x d : ℝ) :
    (p*(x+d)^2+(1-p)*x^2-(p*(x+d)+(1-p)*x)^2)/12 =
    p*(1-p)*d^2/12 := by ring

theorem counted (u v a b : ℝ) :
    (u+v)*(u*a^2+v*b^2)-(u*a+v*b)^2=u*v*(a-b)^2 := by ring

/-- One sign of the curvature comparison excludes a positive exchange
on the tested rest slice, even allowing an additive error. -/
theorem no_positive {E K η c err : ℝ} (hη : 0<η) (he : err<c*E)
    (hk : K≤0) (reading : c*E-η*K≤err) : False := by
  linarith [mul_nonpos_of_nonneg_of_nonpos hη.le hk]

/-- The transverse warp in the two complementary binary menus. -/
theorem swap (k q : ℝ) (h : k= -q) : k+ -(-q)=0 := by linarith

assert_no_sorry term
assert_no_sorry product
assert_no_sorry shared
assert_no_sorry negative
assert_no_sorry energy
assert_no_sorry counted
assert_no_sorry no_positive
assert_no_sorry swap
end Loom.Polarity
