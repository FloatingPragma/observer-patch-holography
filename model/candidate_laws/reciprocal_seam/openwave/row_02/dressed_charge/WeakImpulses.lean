import Lean

/-!
Mechanical calibration test from kinetic readings only. All squared momenta
and scalar products include the same factor c^2. The delivered impulse may
have any angle to the initial momentum.
-/

namespace ReciprocalSeam.WeakImpulses
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F]

def square (R K : F) : F := K*(2*R+K)

/-- Apply the very same impulse twice to a stationary input. -/
theorem repeatKick (R k d : F) (twice : square R d = 4*square R k) :
    2*R*(4*k-d) = d*d-4*k*k := by
  unfold square at twice
  grind

/-- K is the initial kinetic reading. The forward kick raises it by a,
and the opposite kick lowers it by b. The inner product z drops out. -/
theorem symmetric (R K k a b z : F)
    (plus : square R (K+a) = square R K+square R k+2*z)
    (minus : square R (K-b) = square R K+square R k-2*z) :
    2*R*(2*k-(a-b)) = 2*K*(a-b)+a*a+b*b-2*k*k := by
  unfold square at plus minus
  grind

theorem difference (R K k a b z : F)
    (plus : square R (K+a) = square R K+square R k+2*z)
    (minus : square R (K-b) = square R K+square R k-2*z) :
    (a+b)*(2*(R+K)+a-b) = 4*z := by
  unfold square at plus minus
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- Cauchy's inequality on the two physical vectors gives a test without
any calibration of their magnitude, orientation, or number of coordinates. -/
theorem direction (R K k a b z : F)
    (plus : square R (K+a) = square R K+square R k+2*z)
    (minus : square R (K-b) = square R K+square R k-2*z)
    (cauchy : z*z ≤ square R K*square R k) :
    ((a+b)*(2*(R+K)+a-b))*((a+b)*(2*(R+K)+a-b)) ≤
      16*(square R K*square R k) := by
  rw [difference R K k a b z plus minus]
  have h := mul_nonneg (show (0 : F) ≤ 16 by grind)
    (show 0 ≤ square R K*square R k - z*z by grind)
  grind

/-- A rational upper tangent for the free response, with y the ratio
of rest to moving energy. No roots are needed in the detector test. -/
theorem tangent (y : F) (hy : 0 ≤ y) :
    1200*(y+y*y) ≤ 896+1625*y*y*y := by
  have pos : 0 ≤ 65*y+56 := by grind
  have sq : 0 ≤ (5*y-4)*(5*y-4) := by
    by_cases h : 0 ≤ 5*y-4
    · exact mul_nonneg h h
    · have h' : 0 ≤ 4-5*y := by grind
      have := mul_nonneg h' h'
      grind
  have := mul_nonneg sq pos
  grind

end ReciprocalSeam.WeakImpulses
