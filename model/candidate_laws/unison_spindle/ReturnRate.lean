import Std

/-! The finite angle cap and the bet used for returned Spindle signals.
The de Sitter correspondence, light fraction, modular calibration and
detector model are hypotheses. The analytic input in the cap is the
sixth-order lower bound on cosh for a nonnegative argument. -/
namespace Spindle.ReturnRate
open Lean.Grind
variable {K : Type} [CommRing K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]

/-- Tangent at x = 6/5, scaled by 720 times 5^6. -/
theorem tangent (x : K) (hx : 0 ≤ x) :
    3394656*(5*x)+720 ≤
    11250000+225000*(5*x)^2+750*(5*x)^4+(5*x)^6 := by
  let u := 5*x
  have pos : 0 ≤ u := by
    unfold u
    grind
  have sq : 0 ≤ u^2 := OrderedRing.sq_nonneg
  have cu : 0 ≤ u^3 := by
    have := OrderedRing.mul_nonneg sq pos
    grind
  have qu : 0 ≤ u^4 := by
    have := OrderedRing.mul_nonneg sq sq
    grind
  have p : 0 ≤ u^4+12*u^3+858*u^2+9864*u+312480 := by grind
  have t := OrderedRing.mul_nonneg (OrderedRing.sq_nonneg (a := u-6)) p
  change 3394656*u+720 ≤ 11250000+225000*u^2+750*u^4+u^6
  grind

/-- For c = cosh x, alpha*c = theta and x at least scale*theta,
a remote angle times scale cannot exceed 0.663 even when the central
angle has no upper bound. -/
theorem cap (x c alpha theta scale : K) (hx : 0 ≤ x)
    (series : 11250000+225000*(5*x)^2+750*(5*x)^4+(5*x)^6 ≤ 11250000*c)
    (redshift : alpha*c = theta) (optical : scale*theta ≤ x) :
    1000*(alpha*scale) ≤ 663 := by
  subst theta
  have bound := tangent x hx
  have pos : 0 < c := by grind
  by_cases h : 1000*(alpha*scale) ≤ 663
  · exact h
  have bad : 0 < 1000*(alpha*scale)-663 := by grind
  have := OrderedRing.mul_pos bad pos
  grind

/-- The expected score numerator for a clipped binary prediction.
The other ordering follows by exchanging the two answers. -/
theorem clip (p q r : K) (left : r ≤ q) (right : q ≤ p) :
    r*p*(1-q)+(1-r)*(1-p)*q ≤ q*(1-q) := by
  have h : 0 ≤ (q-r)*(p-q) := OrderedRing.mul_nonneg (by grind) (by grind)
  grind

/-- Delaying a single circulation does not change the sum of its
two direct contributions. Subsequent forces can change. -/
theorem delay {R : Type} [CommRing R] (a b next : R) :
    (a+b)+(2*next+(a-b)) = 2*a+2*next := by grind

/-- Rational comparisons used for weak power responses.
The exponential maximum and e > 2.7 enter analytically. -/
theorem powers :
    2*1000^10 < (1073 : Nat)^10 ∧
    10*1073*10 < 663*6*27 ∧ 16*1073*10 < 663*10*27 := by decide

end Spindle.ReturnRate
