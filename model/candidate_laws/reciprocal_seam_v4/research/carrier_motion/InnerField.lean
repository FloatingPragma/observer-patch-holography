import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.InnerField
open Matrix

/-- Once the contact dates have been recovered, both systems of
calibrated linear tests have the same coefficient vector. On the
realized records a trip between the readers and back is the identity. -/
theorem between {C I O R : Type*} [Fintype C] [Fintype I] [Fintype O]
    [DecidableEq C] [Ring R]
    (A : Matrix I C R) (L : Matrix C I R) (B : Matrix O C R) (H : Matrix C O R)
    (ha : L*A=1) (hb : H*B=1) (x : C → R) :
    (B*L).mulVec (A.mulVec x) = B.mulVec x ∧
    (A*H).mulVec (B.mulVec x) = A.mulVec x ∧
    (A*H).mulVec ((B*L).mulVec (A.mulVec x)) = A.mulVec x := by
  have a : (B*L).mulVec (A.mulVec x) = B.mulVec x := by
    rw [mulVec_mulVec, Matrix.mul_assoc, ha, Matrix.mul_one]
  have b : (A*H).mulVec (B.mulVec x) = A.mulVec x := by
    rw [mulVec_mulVec, Matrix.mul_assoc, hb, Matrix.mul_one]
  exact ⟨a,b,by rw [a,b]⟩

/-- The charge comparison can use the actual two incident fluxes.
External radiation is already present in their readings. -/
theorem local_transfer (prev curr q a b x y : ℝ)
    (h : curr=prev-q+a*x-b*y) : prev-curr+a*x-b*y=q := by linarith

/-- Calibrate a pair of contacts having a single common face. -/
theorem shared_face (s t g e : ℝ) (u : s*s=1) (v : t*t=1)
    (h : e=s*t*g/3) : 3*s*t*e=g := by
  rw [h]
  calc
    _ = (s*s)*(t*t)*g := by ring
    _ = g := by rw [u,v,one_mul,one_mul]

/-- No reader of an identical prefix can report two distinct fractions. -/
theorem indistinguishable {R : Type*} (readout : R → ℝ) (r : R)
    (a b : ℝ) (hne : a ≠ b) (ha : readout r=a) : readout r ≠ b := by
  rwa [ha]

/-- A single further flux at lag three separates the two fractions. -/
theorem delayed (a b quiet : ℝ) (h : quiet + a/81 = quiet + b/81) :
    a=b := by linarith

/-- Two commuting panels cannot each realize a full noncommuting algebra
on one preserved code. Matching mean values on fresh copies has no such
intertwining assumption. -/
theorem common_action {Code Screen : Type*} (embed : Code → Screen)
    (faithful : Function.Injective embed)
    (a b : Code → Code) (left right : Screen → Screen)
    (ha : ∀ z, left (embed z) = embed (a z))
    (hb : ∀ z, right (embed z) = embed (b z))
    (hc : ∀ z, left (right z) = right (left z)) (z : Code) :
    a (b z) = b (a z) := by
  apply faithful
  rw [← ha, ← hb, hc, ha, hb]

assert_no_sorry common_action
assert_no_sorry between
assert_no_sorry local_transfer
assert_no_sorry shared_face
assert_no_sorry indistinguishable
assert_no_sorry delayed

end ReciprocalSeamV4.InnerField
