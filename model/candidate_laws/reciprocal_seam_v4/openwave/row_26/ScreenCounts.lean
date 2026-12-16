import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two separation steps for screen_counts.py.  The planar response, common
calibration and bounds on the errors in the integer moments are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ScreenCounts.lean -/

namespace ReciprocalSeam.ScreenCounts

/-- For a recorded z and a model ratio R on the lower branch, screening
the squared complex residual suffices. Here ε² is the desired squared
distance bound. No choice between the two square roots is implicit. -/
theorem lowerBranch {z R : ℂ} {ε : ℝ} (hz : z.im < 0) (hr : R.im ≤ 0)
    (test : Complex.normSq (z^2 - R^2) < ε^2 * z.im^2) :
    Complex.normSq (z - R) < ε^2 := by
  have bound : z.im^2 ≤ Complex.normSq (z + R) := by
    rw [Complex.normSq_apply, Complex.add_im]
    nlinarith [sq_nonneg (z+R).re, sq_nonneg R.im, mul_nonneg_of_nonpos_of_nonpos hz.le hr]
  rw [show z^2 - R^2 = (z-R)*(z+R) by ring, Complex.normSq_mul] at test
  by_contra! bad
  exact test.not_ge (mul_le_mul bad bound (sq_nonneg _) (Complex.normSq_nonneg _))

private theorem unitGap {x y : ℤ} (h : |(x : ℝ) - y| < 1) : x = y := by
  obtain ⟨l,r⟩ := abs_lt.mp h
  have lo : -1 < x-y := by exact_mod_cast l
  have hi : x-y < 1 := by exact_mod_cast r
  omega

/-- The squared planar counts can be assigned to the two planes in only
one unordered way, including when both counts coincide. -/
theorem unordered {n m i j : ℤ}
    (sum : |((n+m : ℤ) : ℝ) - (i+j : ℤ)| < 1)
    (prod : |((n*m : ℤ) : ℝ) - (i*j : ℤ)| < 1) :
    (n = i ∧ m = j) ∨ (n = j ∧ m = i) := by
  have hs := unitGap sum
  have hp := unitGap prod
  have hz : (n-i)*(n-j) = 0 := by
    linarith only [congrArg (fun z => n * z) hs, hp]
  rcases mul_eq_zero.mp hz with h | h
  · exact Or.inl ⟨sub_eq_zero.mp h, by omega⟩
  · exact Or.inr ⟨sub_eq_zero.mp h, by omega⟩

assert_no_sorry lowerBranch
assert_no_sorry unordered

end ReciprocalSeam.ScreenCounts
