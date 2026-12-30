import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The measured conditioning-dose identity and the common positive static
spectral hypothesis have distinct consequences. A separate kinematic example
matches the relative peak dates at every equally spaced receiver. -/

namespace RadiatedPhase.SourceAndField

/-- At one exterior counter, the genuine crest at dose k agrees with the
blank at dose k+1. Pooling the differences eliminates the intermediate bids. -/
theorem pooled_crest (blank hit : ℕ → ℤ) (n : ℕ)
    (next : ∀ k < n, hit k = blank (k + 1)) :
    ∑ k ∈ Finset.range n, (hit k - blank k) = blank n - blank 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih (fun k hk => next k (by omega)), next n (by omega)]
    abel

/-- x times a unit-residue static propagator with squared mass t. -/
noncomputable def scaled (x t : ℝ) : ℝ := x / (x + t)

private theorem weak_growth {x y t : ℝ} (hx : 0 < x) (hxy : x < y) (ht : 0 ≤ t) :
    scaled x t ≤ scaled y t := by
  unfold scaled
  apply (div_le_div_iff₀ (by linarith) (by linarith)).2
  nlinarith [mul_nonneg (sub_nonneg.mpr hxy.le) ht]

private theorem strict_growth {x y t : ℝ} (hx : 0 < x) (hxy : x < y) (ht : 0 < t) :
    scaled x t < scaled y t := by
  unfold scaled
  apply (div_lt_div_iff₀ (by linarith) (by linarith)).2
  nlinarith [mul_pos (sub_pos.mpr hxy) ht]

/-- A finite mixture with the same nonnegative residues at both eigenvalues.
Equality of the two scaled responses excludes every strictly positive
squared mass with positive weight, on this static channel. -/
theorem static_support {ι : Type*} (s : Finset ι) (weight massSq : ι → ℝ)
    {x y : ℝ} (hx : 0 < x) (hxy : x < y)
    (hw : ∀ i ∈ s, 0 ≤ weight i) (ht : ∀ i ∈ s, 0 ≤ massSq i)
    (same : ∑ i ∈ s, weight i * scaled y (massSq i) =
            ∑ i ∈ s, weight i * scaled x (massSq i)) :
    ∀ i ∈ s, 0 < weight i → massSq i = 0 := by
  have zero : ∑ i ∈ s, weight i * (scaled y (massSq i) - scaled x (massSq i)) = 0 := by
    simpa only [mul_sub, Finset.sum_sub_distrib, sub_eq_zero] using same
  have nn : ∀ i ∈ s, 0 ≤ weight i * (scaled y (massSq i) - scaled x (massSq i)) :=
    fun i hi => mul_nonneg (hw i hi) (sub_nonneg.mpr (weak_growth hx hxy (ht i hi)))
  intro i hi pos
  have killed := (Finset.sum_eq_zero_iff_of_nonneg nn).mp zero i hi
  by_contra h
  have strict := strict_growth hx hxy (lt_of_le_of_ne (ht i hi) (Ne.symm h))
  exact (ne_of_gt (mul_pos pos (sub_pos.mpr strict))) killed

/-- A spatially selective receiver can hide a positive mass at *every*
eigenvalue with one common rule. A direct readout plus t times one static
grounded response has gain 1+t/x. Cascading this with a single pole of
squared mass t reproduces the recorded 1/x. This is an alternative
factorization, not a separately measured stage of the native apparatus. -/
theorem pickup_masks_mass {x t : ℝ} (hx : 0 < x) (ht : 0 ≤ t) :
    (1 + t / x) * (1 / (x+t)) = 1 / x := by
  have hxt : 0 < x+t := by linarith
  field_simp

/-- A possible held comparison, conditional on a simple dynamical pole and
a receiver gain independent of the drive frequency. At one fixed spatial
mode, normalizing both predictions by their own DC response cancels that
gain. Any positive squared frequency z below x then distinguishes t>0. -/
theorem driven_ratio_separates {x t z : ℝ} (hz : 0 < z) (hzx : z < x)
    (ht : 0 < t) : (x+t) / (x+t-z) < x / (x-z) := by
  apply (div_lt_div_iff₀ (by linarith) (by linarith)).2
  nlinarith [mul_pos ht hz]

/-- Set c=1. For *any* positive rest mass and any independently chosen
subluminal positive speed, some positive energy and momentum realize both.
Here the source clock and the station spacing still have a free relative
calibration. Even an eventual subluminal calibration alone would not weigh
the carrier. -/
theorem massive_carrier {m v : ℝ} (hm : 0 < m) (hv : 0 < v) (hc : v < 1) :
    ∃ E p : ℝ, 0 < E ∧ 0 < p ∧ E^2 - p^2 = m^2 ∧ p / E = v := by
  have D : 0 < 1-v^2 := by nlinarith [mul_pos (sub_pos.mpr hc) (by linarith : 0 < 1+v)]
  let E := m / Real.sqrt (1 - v^2)
  have hE : 0 < E := div_pos hm (Real.sqrt_pos.mpr D)
  refine ⟨E, v * E, hE, mul_pos hv hE, ?_, ?_⟩
  · have energy : E^2 * (1-v^2) = m^2 := by
      dsimp [E]
      rw [div_pow, Real.sq_sqrt D.le, div_mul_cancel₀ _ D.ne']
    nlinarith [energy]
  · field_simp

/-- If d=2Tv, a peak launched at physical time shift*T crosses the jth
station at tick shift+2j. This includes both imposed pulse spacings, a
one-tick launch delay and a trailing lobe one tick later by shifting the
launch/response time. No identification of envelope spacing with a
carrier eigenfrequency is required. -/
theorem peak_dates (v T shift j : ℝ) :
    v * ((shift + 2*j)*T - shift*T) = j*(2*T*v) := by ring

end RadiatedPhase.SourceAndField
