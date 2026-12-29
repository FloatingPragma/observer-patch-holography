import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Ring.Commute
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.TwoListenerMass

/-- A and B receive the same two emissions on either side of a collinear
timelike coast. The two intervals are in different steady local units.
Only their ratio (C²=periodL/periodR) enters; no phase or emission period. -/
theorem coast_factor (nL nR t x h p m periodL periodR C R : ℝ)
    (hm : 0<m) (hR : 0≤R) (hc : 0<C) (hr : 0<periodR)
    (hn : 0<nR) (hplus : 0<h+p)
    (left : periodL*nL=t+x) (right : periodR*nR=t-x)
    (gain : periodR*C^2=periodL) (read : nR*R^2=nL)
    (coast : h*x=p*t) (shell : (h-p)*(h+p)=m^2) :
    m*(C*R)=h+p := by
  have e : (t+x)*(h-p)=(t-x)*(h+p) := by nlinarith [coast]
  have e' : periodR*nR*((C*R)^2*(h-p)-(h+p))=0 := by
    calc
      _ = (periodR*C^2)*(nR*R^2)*(h-p)-(periodR*nR)*(h+p) := by ring
      _ = 0 := by rw [gain,read,left,right]; linarith only [e]
  have z := (mul_eq_zero.mp e').resolve_left (mul_pos hr hn).ne'
  have sq : (m*(C*R))^2=(h+p)^2 := by
    linear_combination ((C*R)^2)*(-shell)+(h+p)*z
  rcases eq_or_eq_neg_of_sq_eq_sq _ _ sq with pos | neg
  · exact pos
  · have nonneg : 0≤m*(C*R) := mul_nonneg hm.le (mul_nonneg hc.le hR)
    linarith

/-- Energy and longitudinal momentum add to cancel arbitrary backward
null radiation. Both before/after target masses and receiver gains persist. -/
theorem raw_kick (m C pre post h₀ p₀ h₁ p₁ E F : ℝ)
    (before : m*(C*pre)=h₀+p₀) (after : m*(C*post)=h₁+p₁)
    (energy : h₀+E=h₁+F) (momentum : p₀+E=p₁-F) :
    m*C*(post-pre)=2*E := by
  linear_combination after-before-energy-momentum

theorem shared_beam_ratio (a b C da db E : ℝ) (ha : a ≠ 0) (hc : C ≠ 0) (hd : db ≠ 0)
    (first : a*C*da=2*E) (second : b*C*db=2*E) : b/a=da/db := by
  apply (div_eq_div_iff ha hd).mpr
  apply mul_left_cancel₀ hc
  linear_combination second-first

/-- Receiver gains may differ *between* the two beams, provided each is
portable between its two target trials. -/
theorem second_beam (a b C D x y u v E F : ℝ) (ha : a ≠ 0) (hc : C ≠ 0) (hd : D ≠ 0)
    (ax : a*C*x=2*E) (by₁ : b*C*y=2*E)
    (au : a*D*u=2*F) (bv : b*D*v=2*F) : x*v=u*y := by
  have p : a*x=b*y := by apply mul_left_cancel₀ hc; linear_combination ax-by₁
  have q : a*u=b*v := by apply mul_left_cancel₀ hd; linear_combination au-bv
  apply mul_left_cancel₀ ha
  linear_combination v*p-y*q

assert_no_sorry coast_factor
assert_no_sorry raw_kick
assert_no_sorry shared_beam_ratio
assert_no_sorry second_beam
end OPH.TwoListenerMass
