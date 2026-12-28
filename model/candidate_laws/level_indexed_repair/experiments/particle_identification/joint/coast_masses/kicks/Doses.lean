import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-! For the common-ensemble affine-dose hypothesis uᵢ(k)=xᵢ+k bᵢ.
The weights can correlate the intercepts and slopes. No mass conversion is assumed. -/
namespace OPH.KickDoses

/-- The forward difference at dose k, evaluated solely at doses k through k+r. -/
noncomputable def difference (f : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, k => f k
  | r+1, k => difference f r (k+1) - difference f r k

/-- Seven doses suffice for each of the six requested powers, including b=0. -/
theorem affinePowers (x b : ℝ) (r : ℕ) (hr : r ≤ 6) :
    difference (fun k : ℕ => (x + k*b)^r) r 0 = (r.factorial : ℝ) * b^r := by
  interval_cases r <;> norm_num [difference, Nat.factorial] <;> ring

variable {ι : Type*} [Fintype ι]

/-- The r-th raw moment under the same ensemble at each dose. -/
noncomputable def moment (w x b : ι → ℝ) (r k : ℕ) : ℝ :=
  ∑ i, w i * (x i + k * b i)^r

private theorem differenceSum (w : ι → ℝ) (f : ι → ℕ → ℝ) (r k : ℕ) :
    difference (fun j => ∑ i, w i * f i j) r k = ∑ i, w i * difference (f i) r k := by
  induction r generalizing k with
  | zero => rfl
  | succ r ih => simp only [difference, ih, mul_sub, Finset.sum_sub_distrib]

theorem slopeMoments (w x b : ι → ℝ) (r : ℕ) (hr : r ≤ 6) :
    difference (moment w x b r) r 0 = (r.factorial : ℝ) * ∑ i, w i * (b i)^r := by
  unfold moment
  rw [differenceSum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [affinePowers (x i) (b i) r hr]
  ring

/-- The three-dose variance of slopes needs only the first and second raw
    moments. Normalization and a common ensemble at all doses are essential. -/
theorem threeDoseVariance (w x b : ι → ℝ) (hw : ∑ i, w i = 1) :
    (moment w x b 2 2 - 2*moment w x b 2 1 + moment w x b 2 0)/2
      - (moment w x b 1 1 - moment w x b 1 0)^2 =
      ∑ i, w i * (b i - ∑ j, w j * b j)^2 := by
  let μ := ∑ j, w j * b j
  have first := slopeMoments w x b 1 (by decide)
  have second := slopeMoments w x b 2 (by decide)
  norm_num [difference, Nat.factorial] at first second
  have centered : ∑ i, w i * (b i - μ)^2 =
      (∑ i, w i * (b i)^2) - 2*μ*μ + μ^2 := by
    calc
      _ = ∑ i, ((w i * (b i)^2 - (2*μ)*(w i*b i)) + μ^2 * w i) := by
        apply Finset.sum_congr rfl
        intro i _
        ring
      _ = _ := by rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
                       ← Finset.mul_sum, ← Finset.mul_sum, hw]; ring
  change _ = ∑ i, w i * (b i - μ)^2
  rw [centered, first]
  change _ - μ^2 = _
  linarith

/-- A vanishing recovered variance fixes the common slope of every
    positive-weight class. Classes of weight zero remain unobserved. -/
theorem oneVisibleSlope (w x b : ι → ℝ) (hw : ∑ i, w i = 1)
    (hpos : ∀ i, 0 ≤ w i)
    (zero : (moment w x b 2 2 - 2*moment w x b 2 1 + moment w x b 2 0)/2
      - (moment w x b 1 1 - moment w x b 1 0)^2 = 0) :
    ∀ i, 0 < w i → b i = ∑ j, w j * b j := by
  rw [threeDoseVariance w x b hw] at zero
  have each := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => mul_nonneg (hpos i) (sq_nonneg (b i - ∑ j, w j * b j)))).mp zero
  intro i hi
  have hterm := each i (Finset.mem_univ i)
  exact sub_eq_zero.mp (eq_zero_of_pow_eq_zero ((mul_eq_zero.mp hterm).resolve_left hi.ne'))

end OPH.KickDoses
