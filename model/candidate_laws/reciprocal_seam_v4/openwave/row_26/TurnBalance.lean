import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite two-pitch test at independently matched radii. The slope
transfer, volume quadrature and independent scalar calibration are inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TurnBalance.lean -/

namespace ReciprocalSeam.TurnBalance

/-- Normalize the angular reading A = r q δL. Use t = u for the lower
pitch parameter and t = -v for the upper one. -/
theorem normalize {g h a m D X t : ℝ} (positive : 0 < g) (scale : g = 1+a*(1-h))
    (offset : g*t = 1-a*h) (law : g*X = m + a*(D-h*m)) :
    X = D+t*(m-D) := by
  apply mul_left_cancel₀ positive.ne'
  linear_combination law - (m-D)*offset - D*scale

/-- The two pitch probabilities are v/(u+v) and u/(u+v). -/
noncomputable def mix (u v X Y : ℝ) := (v*X + u*Y)/(u+v)

theorem moments {u v X Y m D : ℝ} (hu : 0 < u) (hv : 0 < v)
    (lo : X = D+u*(m-D)) (hi : Y = D+(-v)*(m-D)) :
    mix u v X Y = D ∧ mix u v (X^2) (Y^2) = D^2 + (u*v)*(m-D)^2 := by
  rw [lo, hi]
  unfold mix
  constructor <;> apply (div_eq_iff (add_pos hu hv).ne').mpr <;> ring

variable {ι : Type*} {s : Finset ι} {w D m c : ι → ℝ} {M K T : ℝ}

/-- Pooling raw first and second moments with the same weights. -/
theorem energy (total : ∑ i ∈ s, w i = 1)
    (first : M = ∑ i ∈ s, w i * D i)
    (second : K = ∑ i ∈ s, w i * (D i ^ 2 + c i * (m i - D i)^2)) (target : ℝ) :
    K - 2*target*M + target^2 =
      ∑ i ∈ s, w i * ((D i-target)^2 + c i * (m i - D i)^2) := by
  rw [first, second, show target^2 = (∑ i ∈ s, w i) * target^2 by rw [total, one_mul],
    Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl ?_
  intro i _
  ring

/-- Both residuals are controlled from the same measured moment excess.
The spatial estimate becomes ill-conditioned as one pitch weight vanishes. -/
theorem local_bounds {B : ℝ}
    (weights : ∀ i ∈ s, 0 < w i) (spread : ∀ i ∈ s, 0 < c i)
    (limit : (∑ i ∈ s, w i * ((D i-T)^2 + c i * (m i - D i)^2)) ≤ B)
    (j : ι) (hj : j ∈ s) :
    w j * (D j-T)^2 ≤ B ∧ w j * c j * (m j-T)^2 ≤ (1+c j)*B := by
  have hw := weights j hj
  have hc := spread j hj
  have one := (Finset.single_le_sum (f := fun i =>
      w i * ((D i-T)^2 + c i * (m i - D i)^2))
      (fun i hi => by
        have := weights i hi
        have ci := spread i hi
        positivity) hj).trans limit
  constructor
  · exact le_trans (mul_le_mul_of_nonneg_left
      (le_add_of_nonneg_right (mul_nonneg hc.le (sq_nonneg _))) hw.le) one
  · have bound := mul_le_mul_of_nonneg_left one (by positivity : 0 ≤ 1+c j)
    have gap := mul_nonneg hw.le (sq_nonneg ((D j-T)-c j*(m j-D j)))
    linear_combination bound + gap

theorem exact_test (weights : ∀ i ∈ s, 0 < w i) (total : ∑ i ∈ s, w i = 1)
    (spread : ∀ i ∈ s, 0 < c i)
    (first : M = ∑ i ∈ s, w i * D i)
    (second : K = ∑ i ∈ s, w i * (D i ^ 2 + c i * (m i - D i)^2))
    (mean : M = T) (budget : K ≤ T^2) :
    ∀ i ∈ s, D i = T ∧ m i = T := by
  have lim := energy total first second T
  rw [mean] at lim
  intro i hi
  obtain ⟨hD, hm⟩ := local_bounds weights spread
    (B := 0) (T := T) (D := D) (m := m) (by linarith) i hi
  rw [mul_zero] at hm
  exact ⟨sub_eq_zero.mp (sq_eq_zero_iff.mp
    (le_antisymm (nonpos_of_mul_nonpos_right hD (weights i hi)) (sq_nonneg _))),
    sub_eq_zero.mp (sq_eq_zero_iff.mp
    (le_antisymm (nonpos_of_mul_nonpos_right hm (mul_pos (weights i hi) (spread i hi)))
      (sq_nonneg _)))⟩

/-- Apply to each independently covered sub-band. P denotes π.
The acceleration conclusion is local to the sampled release events. -/
theorem stationarity {P E η dx W V : ℝ} {r a : ι → ℝ}
    (gain : 0 < η) (target : T = E/(4*η))
    (total : ∑ i ∈ s, w i = 1) (source : W = P*E*dx)
    (volume : V = 4*P*dx*(∑ i ∈ s, w i*m i))
    (radii : ∀ i ∈ s, 0 < r i) (release : ∀ i ∈ s, D i = -(r i)^2*a i)
    (result : ∀ i ∈ s, D i = T ∧ m i = T) :
    W-η*V = 0 ∧ ∀ i ∈ s, -a i = E/(4*η*(r i)^2) := by
  have eq := (eq_div_iff (by positivity : 4*η ≠ 0)).mp target
  constructor
  · have replace : (∑ i ∈ s, w i*m i) = ∑ i ∈ s, w i*T :=
      Finset.sum_congr rfl fun i hi => by rw [(result i hi).2]
    rw [volume, source, replace, ← Finset.sum_mul, total]
    linear_combination -P*dx*eq
  · intro i hi
    have := radii i hi
    apply (eq_div_iff (by positivity : 4*η*(r i)^2 ≠ 0)).mpr
    rw [← (result i hi).1, release i hi] at eq
    linear_combination eq

assert_no_sorry normalize
assert_no_sorry moments
assert_no_sorry energy
assert_no_sorry local_bounds
assert_no_sorry exact_test
assert_no_sorry stationarity

end ReciprocalSeam.TurnBalance
