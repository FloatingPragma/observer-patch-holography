import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailDepth

/-- Calibrating a scalar field on the common parallelogram fixes
    the two increments by the exterior star identities. -/
theorem twoBranches (C D E H L F : ℝ)
    (plane : D-C=H-E) (dstar : C+E+L=3*D)
    (estar : D+H+F=3*E) :
    L-D=D+H-2*E ∧ F-E=-(D+H-2*E) := by
  constructor <;> linarith

/-- One omitted branch distinguishes the two angular registrations
    in the local affine response model. -/
theorem sign (phi s y z : ℝ) (hp : phi < 2) (hs : s ≠ 0)
    (core : 2*y = -s) (branch : -phi*y+z=s) :
    phi*y-z= -s ∧ phi*y+z=(1-phi)*s ∧ phi*y+z ≠ -s := by
  have f : phi*(2*y)=phi*(-s) := congrArg (fun x => phi*x) core
  have h : (2-phi)*s ≠ 0 := mul_ne_zero (sub_ne_zero.mpr (ne_of_gt hp)) hs
  refine ⟨by linarith, by linarith, ?_⟩
  intro he
  apply h
  linarith

/-- No exterior linear filter with a nonzero branch contrast can
    extend the same affine reading to B. -/
theorem boundary (B C D E H : ℝ)
    (plane : D-C=H-E) (cstar : B+D=2*C)
    (wide : B+E=C+D) : D+H-2*E=0 := by
  linarith

assert_no_sorry twoBranches
assert_no_sorry sign
assert_no_sorry boundary

end ReciprocalSeamV4.RailDepth
