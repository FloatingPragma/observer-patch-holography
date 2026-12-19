import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Data.Matrix.Mul
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Ring

/-! Two-visit completion counts, moment cancellation and local response algebra.
The identification of the physical volume and area remains a hypothesis. -/

namespace Spindle.Reunion

/-- A matched pair leaves either two signs possible or only one. -/
def multiplicity (here other : Bool) : ℕ := if here = other then 2 else 1

/-- The central choice puts the discrepancy on one side or the other.
Each endpoint meets two partners. The opposite words allow complementary signs. -/
def words (here a b c d : Bool) : ℕ :=
  multiplicity here a * multiplicity here b *
  multiplicity (!here) c * multiplicity (!here) d

theorem count : ∀ a b c d : Bool,
    words true a b c d = 2 ^ (a.toNat + b.toNat + (1-c.toNat) + (1-d.toNat)) ∧
    words true a b c d * words false a b c d = 16 := by decide

variable {I J : Type} [Fintype I]

/-- For a symmetric null projector Q the covariance correction is a sum
of two terms, each annihilated by one of the measured maps. -/
theorem invisible (D : Matrix I J ℝ) (Q B : Matrix I I ℝ)
    (h : Q * D = 0) (h' : D.transpose * Q = 0) :
    D.transpose * (B * Q + Q * B) * D = 0 := by
  rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc D.transpose (B * Q),
    Matrix.mul_assoc B Q, h, ← Matrix.mul_assoc D.transpose Q, h']
  simp

/-- Any volume and area depending only on two stationary statistics stay
fixed on the same two-sided family. This is the remaining entropy residual. -/
theorem residual {E : Type} [AddCommGroup E] [Module ℝ E]
    (area entropy : E →ₗ[ℝ] ℝ) (x : E) (h : area x = 0) (η : ℝ) :
    |entropy x + η * area x| = |entropy x| :=
  OPH.EinsteinBranch.StationarityReadout.blind_transfer area entropy x h η

/-- The Bernoulli cubic and quartic coefficients separate marginal shifts
from the projected pair terms. The identity holds for any real p. -/
theorem determinant (p : ℝ) :
    4 * (1-6*p*(1-p))^2 -
      3 * (1-2*p)^2 * (1-12*p*(1-p)) = 1 := by ring

/-- Multiply the third response by 4b and subtract the known quartic
component. This formula needs neither a small-error limit nor division by b. -/
theorem recover (r L a b c : ℝ) (identity : 4*b^2 - 3*a*c = 1) :
    4*b * (b*r + 3*a*L) - 3*a * (c*r + 4*b*L) = r := by
  calc
    _ = (4*b^2 - 3*a*c) * r := by ring
    _ = r := by rw [identity, one_mul]

assert_no_sorry count
assert_no_sorry invisible
assert_no_sorry residual
assert_no_sorry determinant
assert_no_sorry recover
#print axioms count
#print axioms invisible
#print axioms determinant
#print axioms recover

end Spindle.Reunion
