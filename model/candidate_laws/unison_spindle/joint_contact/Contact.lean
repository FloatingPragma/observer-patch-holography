import Std

/-! Algebraic checks for the two-level mixing and the large-angle estimate.
The exponential, integration and statistical arguments are in METHOD.md. -/

namespace Spindle.JointContact
open Lean.Grind

section Plane

variable {F : Type} [CommRing F]

/-- Twice the traceless part has rows (h,k) and (k,-h).
Its square has a single eigenvalue. -/
theorem square (h k a b : F) :
    h*(h*a+k*b)+k*(k*a-h*b) = (h*h+k*k)*a ∧
    k*(h*a+k*b)-h*(k*a-h*b) = (h*h+k*k)*b := by grind

/-- If t is the tilt of the first eigenvector, (1,t) and
(-t,1) diagonalize the same two-level matrix. -/
theorem tilt (h k d t : F) (one : d = h+k*t) (two : k = (h+d)*t) :
    h+k*t = d ∧ k-h*t = d*t ∧ -h*t+k = d*t ∧ -k*t-h = -d := by grind

/-- The diagonal projector and its complement sum to the identity.
The coefficients are written with their common denominator. -/
theorem weights (a b e t : F) :
    (a+t*e+t*t*b)+(t*t*a-t*e+b) = (1+t*t)*(a+b) := by grind

end Plane

/-- The free generator need not commute with the drive. The large
scalar multiple of B produces xV in the integration by parts. -/
theorem commutator {R : Type} [Ring R] (X K H D V : R)
    (comm : X*K-K*X = V) :
    (H-X)*K-K*(D-X) = H*K-K*D-V := by
  rw [Ring.sub_eq_add_neg H X, Ring.sub_eq_add_neg D X, Semiring.right_distrib,
      Semiring.left_distrib, Ring.neg_mul, Ring.mul_neg]
  grind

/-- The complex linear coefficient of any doublet phase has
support bounded by its magnitude. -/
theorem support (a b c s : Rat) (unit : c*c+s*s = 1) :
    (a*c+b*s)*(a*c+b*s) ≤ a*a+b*b := by
  have sq : 0 ≤ (a*s-b*c)*(a*s-b*c) := by
    by_cases h : 0 ≤ a*s-b*c
    · exact Rat.mul_nonneg h h
    · have h' : 0 ≤ -(a*s-b*c) := by grind
      have := Rat.mul_nonneg h' h'
      grind
  have id : (a*c+b*s)*(a*c+b*s)+(a*s-b*c)*(a*s-b*c) =
      (a*a+b*b)*(c*c+s*s) := by grind
  rw [unit] at id
  grind

/-- Maximum interpolation error on an interval at the given
second derivative bound. -/
theorem interpolation (x y : Rat) : 4*x*y ≤ (x+y)*(x+y) := by
  by_cases h : x ≤ y
  · have h' : 0 ≤ y-x := by grind
    have := Rat.mul_nonneg h' h'
    grind
  · have h' : 0 ≤ x-y := by grind
    have := Rat.mul_nonneg h' h'
    grind

end Spindle.JointContact
