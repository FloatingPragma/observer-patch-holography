import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra for uniform spherical balls at fixed proper volume.
The volume integral, differentiation and its application to measured
contrasts are separate from these finite implications. -/

namespace ReciprocalSeam.VolumeConvexity

/-- For dot = d/d log K, the two derivative identities force the
barrier H = k(2k²−1)−y upwards whenever H ≤ 0. -/
theorem barrier (k y dk dy : ℝ) (hk : 0 < k) (small : k < 1)
    (floor : y ≤ k^3)
    (volume : 2*k^2*dk = y-k^3) (rim : 2*k^3*dy = y^2-1)
    (nonpos : k*(2*k^2-1)-y ≤ 0) : 0 < (6*k^2-1)*dk-dy := by
  have hp : 0 < k^3 := pow_pos hk _
  have pos : 0 < (1-k^2)^2*(2*k^2+1) := by
    have h : 0 < 1-k^2 := by nlinarith
    exact mul_pos (pow_pos h _) (by nlinarith)
  have term := mul_nonpos_of_nonneg_of_nonpos
    (show 0 ≤ 4*k^3-y by linarith only [hp,floor]) nonpos
  apply pos_of_mul_pos_right _ (show 0 ≤ 2*k^3 by linarith only [hp])
  linarith only [pos, term, rim, congrArg (fun x => (6*k^2-1)*k*x) volume]

/-- Once H > 0, the fractional area loss per unit K grows. -/
theorem areaSlope (k y dk : ℝ) (hk : 0 < k)
    (volume : 2*k^2*dk = y-k^3) (above : 0 < k*(2*k^2-1)-y) :
    1-k^2 < -2*k*dk := by
  apply lt_of_mul_lt_mul_left _ hk.le
  linarith only [volume, above]

/-- Finite weighted moments after integrating the decreasing radial
weight by parts. V, p, q represent volume factor and first two derivatives. -/
theorem moments {ι : Type*} [Fintype ι] (w u : ι → ℝ) (V p q : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hv : 0 < V)
    (mass : ∑ i, w i = 2*V)
    (first : (∑ i, w i * u i) = 20*p/3)
    (second : (∑ i, w i * u i^2) = 56*q/9) :
    25*p^2 ≤ 7*V*q := by
  have variance : 0 ≤ (9*V^2)*(56*q/9) - (60*V*p)*(20*p/3) + (100*p^2)*(2*V) := by
    calc
      0 ≤ ∑ i, w i * (3*V*u i - 10*p)^2 :=
        Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
      _ = ∑ i, ((9*V^2)*(w i * u i^2) - (60*V*p)*(w i * u i) + (100*p^2)*w i) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        ring
      _ = _ := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
          ← Finset.mul_sum, ← Finset.mul_sum, mass, first, second]
  apply le_of_mul_le_mul_left _ hv
  linarith only [variance]

/-- Numerator of the second derivative of h(1−h), h = V^(-2/3),
after removing the strictly positive factor 2h/(9V²). -/
theorem convexity (V p q h : ℝ) (hp : 0 < p) (range : 10/13 < h)
    (bound : 25*p^2 ≤ 7*V*q) :
    0 < 3*(2*h-1)*V*q - (14*h-5)*p^2 := by
  linarith only [mul_le_mul_of_nonneg_left bound (show 0 ≤ 2*h-1 by linarith),
    mul_pos (show 0 < 13*h-10 by linarith) (pow_pos hp 2)]

assert_no_sorry barrier
assert_no_sorry areaSlope
assert_no_sorry moments
assert_no_sorry convexity

end ReciprocalSeam.VolumeConvexity
