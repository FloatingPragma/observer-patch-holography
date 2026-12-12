import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
The six readings test a finite reciprocal extension in its orthonormal
frequency basis. The angular comparison requires an independently qualified
free null ray in a static vacuum. Its calibration is a separate premise.
-/

namespace ReciprocalSeam.Horizon

def cubic (k : ℝ) := 729 * k^3 - 1458 * k^2 + 954 * k - 204

variable {ι : Type*} (s : Finset ι) (a k : ι → ℝ)

/-- A zero squared residual leaves no excitation outside the indicated sector. -/
theorem no_extra (x : ι → ℝ)
    (h : ∑ i ∈ s, (x i)^2 = 0) (i : ι) (hi : i ∈ s) : x i = 0 := by
  have le : (x i)^2 ≤ ∑ j ∈ s, (x j)^2 :=
    Finset.single_le_sum (f := fun j => (x j)^2) (fun j _ => sq_nonneg _) hi
  rw [h] at le
  nlinarith

/-- a is the vector of real launch amplitudes after unit normalization.
The seven moments include the launch itself. -/
theorem from_moments
    (h0 : ∑ i ∈ s, a i ^ 2 = 1)
    (h1 : ∑ i ∈ s, a i ^ 2 * k i = 37/54)
    (h2 : ∑ i ∈ s, a i ^ 2 * k i^2 = 13/27)
    (h3 : ∑ i ∈ s, a i ^ 2 * k i^3 = 757/2187)
    (h4 : ∑ i ∈ s, a i ^ 2 * k i^4 = 1666/6561)
    (h5 : ∑ i ∈ s, a i ^ 2 * k i^5 = 33590/177147)
    (h6 : ∑ i ∈ s, a i ^ 2 * k i^6 = 76420/531441) :
    ∀ i ∈ s, a i * cubic (k i) = 0 := by
  apply no_extra s (fun i => a i * cubic (k i))
  have form (i : ι) : (a i * cubic (k i))^2 =
      41616 * a i^2 - 389232 * (a i^2 * k i) + 1504980 * (a i^2 * k i^2)
      - 3079296 * (a i^2 * k i^3) + 3516696 * (a i^2 * k i^4)
      - 2125764 * (a i^2 * k i^5) + 531441 * (a i^2 * k i^6) := by
    unfold cubic
    ring
  simp only [form, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [h0,h1,h2,h3,h4,h5,h6]
  norm_num

/-- Every power of the full operator on this launch stays in the first
three vectors, even in a model with arbitrarily many extra modes. -/
theorem every_power (h : ∀ i ∈ s, a i * cubic (k i) = 0) (n : ℕ) :
    ∃ u v w : ℝ, ∀ i ∈ s, a i * k i ^ n =
      a i * (u + v * k i + w * k i ^ 2) := by
  induction n with
  | zero =>
    refine ⟨1,0,0,?_⟩
    intro i _
    simp
  | succ n ih =>
    obtain ⟨u,v,w,ih⟩ := ih
    refine ⟨204*w/729, u-954*w/729, v+2*w, ?_⟩
    intro i hi
    rw [pow_succ, ← mul_assoc, ih i hi]
    have z := congrArg (fun x : ℝ => w * x / 729) (h i hi)
    unfold cubic at z
    linarith only [z]

/-- In Cartesian areal coordinates the null equation kills the spatial
connection term. The equation for each component comes from the static metric. -/
theorem straight (acc K x time space : ℝ) (ray : time = space)
    (geodesic : acc + K*x*(space-time) = 0) : acc = 0 := by
  simpa [ray] using geodesic

/-- Quarter-circle stations give equal squared radial and tangential
coordinate components. q denotes squared lapse, m squared tangential fraction. -/
theorem bearing (q time radial tangent m : ℝ)
    (nonzero : 0 < time) (chord : radial = tangent)
    (null : q*time = radial + q*tangent)
    (reading : m*time = tangent) : m * (1 + q) = q := by
  apply mul_right_cancel₀ nonzero.ne'
  rw [chord, ← reading] at null
  linarith only [null]

/-- One independent reading sufficient for the area premise. The factor
is 4π, r2 is squared shell radius and k = Λ/3 on this branch. -/
theorem identify (screen shell factor r2 k m : ℝ)
    (hk : k ≠ 0) (hm : m ≠ 1) (hr : r2 ≠ 0)
    (area : shell = factor * r2)
    (station : m * (1 + (1-k*r2)) = 1-k*r2)
    (test : screen * (1-2*m) = shell * (1-m)) :
    screen = factor / k := by
  apply (eq_div_iff hk).2
  apply mul_right_cancel₀ (sub_ne_zero.mpr hm.symm)
  apply mul_right_cancel₀ hr
  rw [area] at test
  have z := congrArg (fun x : ℝ => screen*x) station
  linarith only [z,test]

end ReciprocalSeam.Horizon
