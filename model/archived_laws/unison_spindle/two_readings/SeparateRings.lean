import Std

/-! Algebra for two opening readings. The Gaussian integration and circuit
bounds are separate hypotheses checked in the calculation and its tests. -/
namespace Spindle.SeparateRings
open Lean.Grind

variable {K : Type} [CommRing K]

/-- Every measured block of the same single harmonic has proportional
second and fourth responses. -/
theorem one_seam (p q a b : K) :
    (p*a)*(q*b) - (p*b)*(q*a) = 0 := by grind

/-- Eliminate a two by two local response, keeping the contribution
from neighbouring corners. -/
theorem eliminate (a b c d x y u v s t : K)
    (first : a*x+c*y+u=s) (second : b*x+d*y+v=t) :
    (a*d-b*c)*x=d*(s-u)-c*(t-v) ∧
    (a*d-b*c)*y=a*(t-v)-b*(s-u) := by
  rw [← first, ← second]
  grind

/-- The measured contact weight gives the same phase noise after
division by the dimension, with denominators cleared. -/
theorem equal_noise (w m d : K)
    (choice : 2*m*(2*w-1)^2=3*d^2-2*m) :
    4*m*(w^2+(1-w)^2)=3*d^2 := by grind

variable [LE K] [LT K] [Std.IsLinearOrder K] [Std.LawfulOrderLT K] [OrderedRing K]

/-- Apply the local inverse before taking a maximum over the sphere.
The right side y is the maximum absolute detector response. -/
theorem stable (x y : K) (hy : 0 ≤ y)
    (estimate : 100*x ≤ 1900*y+47*x) : x ≤ 36*y := by grind

theorem no_kernel (x : K) (hx : 0 ≤ x)
    (estimate : 100*x ≤ 47*x) : x=0 := by grind

/-- Starting with the zero estimate, each further radius multiplies
the maximum error bound by at most 47/100. -/
theorem local_error (err : Nat → K)
    (shrink : ∀ i, 100*err (i+1) ≤ 47*err i) (n : Nat) :
    100^n*err n ≤ 47^n*err 0 := by
  have pos : ∀ j : Nat, 0 ≤ (100:K)^j := by
    intro j
    induction j with
    | zero => grind
    | succ i ih =>
      rw [Semiring.pow_succ]
      exact OrderedRing.mul_nonneg ih (by grind)
  induction n with
  | zero => grind
  | succ i ih =>
    have h := OrderedRing.mul_nonneg (pos i)
      (show 0 ≤ 47*err i - 100*err (i+1) by have := shrink i; grind)
    rw [Semiring.pow_succ, Semiring.pow_succ]
    grind

end Spindle.SeparateRings
