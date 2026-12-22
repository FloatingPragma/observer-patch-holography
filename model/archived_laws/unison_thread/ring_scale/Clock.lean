import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite parts of the two-leg check. The metric, radial constraints,
continuum integrals and physical calibration are conditional inputs. -/
namespace Thread.RingScale

/-- Join two positive pieces of the action. The quantities B and D here
absorb the geometric prefactors. A one-piece reading obeys equality. -/
theorem join {B D b d x y : ℝ}
    (hB : 0 ≤ B) (hD : 0 ≤ D) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (hx : x^2 ≤ B*D) (hy : y^2 ≤ b*d) :
    (x+y)^2 ≤ (B+b)*(D+d) := by
  have h := mul_le_mul hx hy (sq_nonneg y) (mul_nonneg hB hD)
  have t : 2*x*y ≤ B*d + b*D := by
    by_contra! bad
    have hp := add_nonneg (mul_nonneg hB hd) (mul_nonneg hb hD)
    have hm := mul_pos (sub_pos.mpr bad) (add_pos_of_pos_of_nonneg (lt_of_le_of_lt hp bad) hp)
    nlinarith [sq_nonneg (B*d-b*D)]
  nlinarith

/-- Pressure and mass terms combine in the radial derivative of log(N/√F).
All three derivatives below have been multiplied by r²F. -/
theorem radial {m w p ρ dN dF : ℝ} (hw : 0 ≤ w) (h : 0 ≤ ρ+p)
    (hn : dN = m+w*p) (hf : dF = m-w*ρ) : dF ≤ dN := by
  nlinarith [mul_nonneg hw h]

/-- Squared separation in units of the larger endpoint radius. -/
theorem support (u c : ℝ) :
    c^2*(1-c^2/4) ≤ (1-u)^2+u*c^2 := by
  nlinarith [sq_nonneg (u-(1-c^2/2))]

/-- The two exponential envelopes intersect at height h G where G is
the geometric mean of the endpoint radii. Their total integral is
2h G - R - S. -/
theorem envelope {G R S c h : ℝ} (g : 0 < G) (r : 0 < R)
    (mean : G^2 = R*S) (length : G*c ≤ 2*h*G-R-S) :
    1+c/2 ≤ h := by
  have hg : 2*G ≤ R+S := by
    apply le_of_mul_le_mul_left _ r
    nlinarith [sq_nonneg (G-R)]
  apply le_of_mul_le_mul_left _ g
  nlinarith

/-- Two independently bounded legs share A's available clock budget.
No synchronization of A and B enters. -/
theorem exposure {a b q X : ℝ} (ha : 0.1321 ≤ a) (hb : 0.1321 ≤ b)
    (h : a+b ≤ q*X) (hq : q ≤ 0.122944) (hX : 0 < X) : 2.148 < X := by
  nlinarith [mul_le_mul_of_nonneg_right hq hX.le]

/-- Algebra of the two calibration models at the same measured q. -/
theorem conformal {m α R τ q : ℝ} (hm : m = α*R) (ht : τ = R*q) :
    m*τ = α*q*R^2 ∧ τ*α = m*q := by
  rw [hm, ht]
  constructor <;> ring

/-- The same normalized leg cost in coasting and static charts fixes
neither interval gain. Two measured intervals can exclude one of them. -/
theorem clocks {a b z : ℝ} (positive : 0 < a) (expanding : 1 < z)
    (coast : b = z*a) : b ≠ a := by
  nlinarith [mul_lt_mul_of_pos_right expanding positive]

/-- Multiply the two bounds from adjacent coasting intervals.
A accounts for b₁/b₂, B for d₂/d₁, s for the duration ratio,
r for growth and K for the variation in action weight. -/
theorem weight {A B s r K : ℝ}
    (ha : 0 ≤ A) (hk : 0 < K) (hs : 0 < s)
    (h1 : r*s ≤ K*A) (h2 : 1 ≤ K*B*s) :
    r ≤ K^2*A*B := by
  have h := mul_le_mul h1 h2 (by norm_num) (mul_nonneg hk.le ha)
  apply le_of_mul_le_mul_right _ hs
  nlinarith

theorem rescale {f τ m R : ℝ} :
    (f*m)*(f*τ)*R^2 = (m*τ)*(f*R)^2 ∧
    (f*τ)*m = τ*(f*m) ∧ (f*τ)*R = τ*(f*R) := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

assert_no_sorry rescale
assert_no_sorry weight
assert_no_sorry join
assert_no_sorry radial
assert_no_sorry support
assert_no_sorry envelope
assert_no_sorry exposure
assert_no_sorry conformal
assert_no_sorry clocks
end Thread.RingScale
