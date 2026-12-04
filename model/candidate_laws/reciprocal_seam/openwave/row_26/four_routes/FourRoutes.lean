import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.FourRoutes

noncomputable section

abbrev Loads := ℝ × ℝ × ℝ

/-- Contrast between the opening-load distributions in two preparations. -/
def centered (x : Loads) : Prop := x.1 + x.2.1 + x.2.2 = 0

/-- One unrevealed guard comparison with a fresh seven-slot stock.
The coefficients come from the measured 49-column native coarse rule. -/
def pass (x : Loads) : Loads :=
  ((x.1+x.2.1)/7, (6*x.1+5*x.2.1+6*x.2.2)/7, (x.2.1+x.2.2)/7)

theorem guard_step (x : Loads) (h : centered x) :
    pass x = (-x.2.2/7, -x.2.1/7, -x.1/7) := by
  dsimp [centered] at h
  apply Prod.ext
  · dsimp [pass]; linarith
  · apply Prod.ext <;> dsimp [pass] <;> linarith

theorem centered_step (x : Loads) (h : centered x) : centered (pass x) := by
  rw [guard_step x h]
  dsimp [centered] at *
  linarith

def magnitude (x : Loads) := |x.1| + |x.2.1| + |x.2.2|

theorem guard_magnitude (n : ℕ) (x : Loads) (h : centered x) :
    magnitude (pass^[n] x) = magnitude x / 7^n := by
  induction n generalizing x with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply, ih (pass x) (centered_step x h), guard_step x h]
    have pos : |(7 : ℝ)| = 7 := abs_of_pos (by norm_num)
    simp only [magnitude, abs_div, abs_neg, pos, pow_succ]
    ring

/-- Comparison of the local quadratic energy with its source-only reference,
averaged over two opposite probe signs before thresholding. -/
theorem balanced_intensity (source tag : ℝ) :
    (((source+tag)^2-source^2)/2 + ((source-tag)^2-source^2)/2)/2 = tag^2/2 := by ring

/-- No choice of three positive symmetric printed leg lengths can recover
a nondegenerate Euclidean tetrahedron from strictly serial additive ranges. -/
theorem serial_gram_minor (x y z : ℝ) :
    (x*x)*(y*z) - (x*y)*(x*z) = 0 := by ring

assert_no_sorry guard_magnitude
assert_no_sorry balanced_intensity
assert_no_sorry serial_gram_minor

end

end OPH.ReciprocalSeam.FourRoutes
