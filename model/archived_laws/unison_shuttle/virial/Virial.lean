import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three-cut stress comparison. Weak Ward, integrability, the placement
of the cuts and the aperture estimates are external hypotheses. -/
namespace Shuttle.Virial

/-- Given the two integrated moment balances, eliminate the radial
momentum at the middle cut. K and L are triangular integrals. -/
theorem threeCuts (A B C h J K L : ℝ)
    (past : A = B - 2*h*J + 2*K) (future : C = B + 2*h*J + 2*L) :
    A + C - 2*B = 2*(K+L) := by linarith

/-- E is positive conserved total energy and q is the averaged spatial
trace divided by E. An upper bound on both endpoint moments limits q. -/
theorem traceLimit (A B C E h R q : ℝ) (pos : 0 < E)
    (middle : 0 ≤ B) (left : A ≤ E*R^2) (right : C ≤ E*R^2)
    (balance : A+C-2*B = 2*E*q*h^2) : q*h^2 ≤ R^2 := by
  by_contra! bad
  have large := mul_lt_mul_of_pos_left bad pos
  linarith

/-- A nonzero traceless source has q = 1. -/
theorem reach (h R : ℝ) (radius : 0 ≤ R)
    (bound : 1*h^2 ≤ R^2) : h ≤ R := by
  by_contra! bad
  nlinarith

/-- At a fixed shell the weighted spatial trace must vanish. -/
theorem shell (E h q I : ℝ) (pos : 0 < E) (elapsed : 0 < h)
    (balance : I+I-2*I = 2*E*q*h^2) : q = 0 := by
  have z : (2*E*h^2)*q = 0 := by linarith
  exact (mul_eq_zero.mp z).resolve_left
    (ne_of_gt (mul_pos (mul_pos (by norm_num) pos) (sq_pos_of_pos elapsed)))

/-- A measured bound F on a flux norm transfers to an energy bound
when the disjoint collar estimate is available. -/
theorem collars (E k F x : ℝ) (ck : 0 ≤ k) (lo : 0 ≤ F)
    (flux : F ≤ x) (energy : k*x^2 ≤ E) : k*F^2 ≤ E := by
  exact le_trans (mul_le_mul_of_nonneg_left (by nlinarith : F^2 ≤ x^2) ck) energy

/-- D is the dual norm squared. The measured lower bound on the contrast
and a bound on Maxwell stress imply an aperture-dependent cost. -/
theorem finiteWindows (A B C E R K D L W k : ℝ)
    (positive : 0 < D) (coef : 0 ≤ k)
    (contrast : L^2 ≤ D*W) (pressure : k*W ≤ K)
    (middle : 0 ≤ B) (left : A ≤ E*R^2) (right : C ≤ E*R^2)
    (balance : A+C-2*B = 2*K) : k*L^2 ≤ D*(E*R^2) := by
  have enough : k*W ≤ E*R^2 := by linarith
  have h := mul_le_mul_of_nonneg_left contrast coef
  have j := mul_le_mul_of_nonneg_left enough positive.le
  linarith

assert_no_sorry threeCuts
assert_no_sorry traceLimit
assert_no_sorry reach
assert_no_sorry shell
assert_no_sorry collars
assert_no_sorry finiteWindows

end Shuttle.Virial
