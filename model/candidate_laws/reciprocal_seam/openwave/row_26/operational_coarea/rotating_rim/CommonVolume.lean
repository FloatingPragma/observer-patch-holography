import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
Three rotated readings. The common-volume coefficients need never be read.
The equations use the reciprocal price h = log(7)/η, with any common
conversion of the angular areas absorbed into η.
-/
namespace OPH.RotatingRim
set_option autoImplicit false

/-- Every common scalar volume leaves a nonzero normalized change. -/
theorem direction (a b c : ℝ) :
    ∃ x y z : ℝ, x+y+z=0 ∧ a*x+b*y+c*z=0 ∧ (x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) := by
  by_cases hab : a=b
  · refine ⟨1,-1,0,by ring,by rw [hab]; ring, Or.inl one_ne_zero⟩
  · exact ⟨b-c,c-a,a-b,by ring,by ring,Or.inr (Or.inr (sub_ne_zero.mpr hab))⟩

theorem sector_response {x y z : ℝ} (hs : x+y+z=0) (a : ℝ) :
    a*x + (a*x + 2*a*y + 2*a*z) = 0 := by
  linear_combination 2*a*hs

/-- A whole patch with the same derivative B for all orientations cannot work. -/
theorem common_fails {x y z B : ℝ} (hs : x+y+z=0)
    (hn : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0)
    (hx : x+B=0) (hy : y+B=0) (hz : z+B=0) : False := by
  rcases hn with h|h|h <;> apply h <;> linarith

/-- A lower bound on the directed residual. The common part drops out. -/
theorem lower {x y z a b c u : ℝ} (hs : x+y+z=0)
    (ha : u ≤ a) (hb : u ≤ b) (hc : u ≤ c) (B : ℝ) :
    u*(x^2+y^2+z^2) ≤
      x*(a*x+B)+y*(b*y+B)+z*(c*z+B) := by
  have e : (x+y+z)*B=0 := by rw [hs, zero_mul]
  linarith [mul_le_mul_of_nonneg_right ha (sq_nonneg x),
    mul_le_mul_of_nonneg_right hb (sq_nonneg y),
    mul_le_mul_of_nonneg_right hc (sq_nonneg z)]

/-- B is the common term D·d. gᵢ is Sᵢ+2Dᵢ. -/
theorem sum_rule {x y z D E F S T U h : ℝ} (hs : x+y+z=0)
    (hx : (h+S-D)*x+(D*x+E*y+F*z)=0)
    (hy : (h+T-E)*y+(D*x+E*y+F*z)=0)
    (hz : (h+U-F)*z+(D*x+E*y+F*z)=0) :
    (S+2*D)*x+(T+2*E)*y+(U+2*F)*z=0 := by
  linear_combination hx+hy+hz-h*hs

/-- Besides normalization the sum rule selects the direction up to scale. -/
theorem parallel {x y z a b c : ℝ} (hs : x+y+z=0)
    (hn : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) (hg : a*x+b*y+c*z=0) (hd : b-c ≠ 0) :
    x ≠ 0 ∧ (b-c)*y=(c-a)*x ∧ (b-c)*z=(a-b)*x := by
  have p : (b-c)*y=(c-a)*x := by linear_combination hg-c*hs
  have q : (b-c)*z=(a-b)*x := by linear_combination b*hs-hg
  refine ⟨?_,p,q⟩
  intro h
  rw [h, mul_zero] at p q
  exact hn.elim (fun e => e h) (fun r => r.elim
    (fun e => e ((mul_eq_zero.mp p).resolve_left hd))
    (fun e => e ((mul_eq_zero.mp q).resolve_left hd)))

/-- If d=(x,y,z) is parallel to (r,s,t), the measured area response to
(r,s,t) must be parallel to it too, regardless of the price h. -/
theorem minor {x y z D E F S T r s t h : ℝ} (hn : x ≠ 0)
    (p : r*y=s*x) (q : r*z=t*x)
    (hx : (h+S-D)*x+(D*x+E*y+F*z)=0)
    (hy : (h+T-E)*y+(D*x+E*y+F*z)=0) :
    r*((T-E)*s+(D*r+E*s+F*t))-s*((S-D)*r+(D*r+E*s+F*t))=0 := by
  have a : x*((h+S-D)*r+(D*r+E*s+F*t))=0 := by
    linear_combination r*hx - E*p - F*q
  have b : x*((h+T-E)*s+(D*r+E*s+F*t))=0 := by
    linear_combination r*hy - (h+T)*p - F*q
  have aa := (mul_eq_zero.mp a).resolve_left hn
  have bb := (mul_eq_zero.mp b).resolve_left hn
  linear_combination r*bb-s*aa

assert_no_sorry direction
assert_no_sorry sector_response
assert_no_sorry common_fails
assert_no_sorry lower
assert_no_sorry sum_rule
assert_no_sorry parallel
assert_no_sorry minor
end OPH.RotatingRim
