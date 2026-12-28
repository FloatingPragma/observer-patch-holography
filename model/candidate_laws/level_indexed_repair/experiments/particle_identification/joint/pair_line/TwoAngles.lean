import Mathlib.Tactic

/-! In one target rest frame normalize the incident energy to 1, put
`a = M/E` and `z = μ²/E²`, and measure outgoing energy fractions `u` at a
right angle and `v` at a backscatter. The supplied premises are elastic
two-body energy–momentum closure on the same mass shells and calibrated
energies and angles. Frequencies can stand for energies only with a common
independent energy–frequency calibration. -/

namespace OPH.TwoAngleRecoil

structure Equations (u v a z : ℝ) : Prop where
  right_angle : (1 + a) * u = a + z
  back_angle : (1 + a)^2 * (u-v)^2 = (1-z) * (v^2-z)

/-- At backscatter the two spatial momenta point oppositely. Once the
right-angle equation eliminates `a+z`, that unsquared physical branch
gives both the squared equation and the sign used in the converse test. -/
theorem backscatter_branch {u v a z : ℝ} (ha : 0 < a) (hz : z ≤ 1) (hv : z ≤ v^2)
    (back : (1+a)*(u-v) = Real.sqrt (1-z) * Real.sqrt (v^2-z)) :
    (1+a)^2 * (u-v)^2 = (1-z)*(v^2-z) ∧ v ≤ u := by
  constructor
  · rw [← mul_pow, back, mul_pow, Real.sq_sqrt (sub_nonneg.mpr hz),
      Real.sq_sqrt (sub_nonneg.mpr hv)]
  · have positive : 0 < 1+a := by linarith
    have nonneg : 0 ≤ (1+a)*(u-v) := back ▸ mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    by_contra! h
    exact (not_lt_of_ge nonneg) (mul_neg_of_pos_of_neg positive (sub_neg.mpr h))

noncomputable def H (u v : ℝ) : ℝ := ((u-v)/(1-u))^2

private theorem scaled {u v a z : ℝ} (r : Equations u v a z) (hu : u < 1) (hz : z < 1) :
    (1-z) * H u v = v^2-z := by
  have aux : (1+a)*(1-u) = 1-z := by nlinarith only [r.right_angle]
  have rearrange : (1-z)*((u-v)/(1-u)) = (1+a)*(u-v) := by
    rw [← aux]
    field_simp [(sub_pos.mpr hu).ne']
  apply mul_left_cancel₀ (sub_pos.mpr hz).ne'
  calc
    (1-z)*((1-z)*H u v) = ((1-z)*((u-v)/(1-u)))^2 := by unfold H; ring
    _ = (1+a)^2 * (u-v)^2 := by rw [rearrange, mul_pow]
    _ = _ := r.back_angle

theorem inverse {u v a z : ℝ} (r : Equations u v a z) (hu : u < 1) (hz : z < 1) :
    (1-H u v)*z = v^2-H u v ∧ a*(1-u) = u-z := by
  constructor
  · nlinarith only [scaled r hu hz]
  · nlinarith only [r.right_angle]

theorem h_lt_one {u v a z : ℝ} (r : Equations u v a z) (hu : u < 1) (hz : z < 1)
    (hv : 0 < v) (ord : v ≤ u) : H u v < 1 := by
  have small : v^2 < 1 := by
    nlinarith only [mul_pos (sub_pos.mpr (ord.trans_lt hu)) (show 0 < 1+v by linarith)]
  by_contra! h
  nlinarith only [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hz.le), scaled r hu hz, small]

/-- The observations fix both mass ratios on this physical branch. -/
theorem recover {u v a z : ℝ} (r : Equations u v a z) (hu : u < 1) (hz : z < 1)
    (hv : 0 < v) (ord : v ≤ u) :
    z = (v^2-H u v)/(1-H u v) ∧ a = (u-z)/(1-u) := by
  obtain ⟨mass, target⟩ := inverse r hu hz
  constructor
  · exact (eq_div_iff (sub_pos.mpr (h_lt_one r hu hz hv ord)).ne').mpr (by rwa [mul_comm])
  · exact (eq_div_iff (sub_pos.mpr hu).ne').mpr target

/-- The denominator in the factored inverse is positive on the physical
branch. This form makes the sign of the massive correction explicit. -/
theorem factored_inverse {u v a z : ℝ} (r : Equations u v a z) (hu : u < 1) (hz : z < 1)
    (hv : 0 < v) (ord : v ≤ u) :
    0 < 1-2*u+v ∧ z = u*((2-u)*v-u)/(1-2*u+v) := by
  have dpos := sub_pos.mpr hu
  have qnon := div_nonneg (sub_nonneg.mpr ord) dpos.le
  have qsq : ((u-v)/(1-u))^2 < (1:ℝ)^2 := by simpa [H] using h_lt_one r hu hz hv ord
  have qlt := (div_lt_one dpos).mp ((sq_lt_sq₀ qnon zero_le_one).mp qsq)
  have pos : 0 < 1-2*u+v := by linarith
  refine ⟨pos, (eq_div_iff pos.ne').mpr ?_⟩
  have mass := (inverse r hu hz).1
  unfold H at mass
  field_simp [dpos.ne'] at mass
  apply mul_left_cancel₀ (sub_pos.mpr (ord.trans_lt hu)).ne'
  nlinarith only [mass]

theorem null_iff_reciprocal_shifts {u v a z : ℝ} (r : Equations u v a z)
    (hu : u < 1) (hz : z < 1) (hv : 0 < v) (ord : v ≤ u) :
    z = 0 ↔ 1/v-1 = 2*(1/u-1) := by
  have denom := (sub_pos.mpr hu).ne'
  have reciprocal : 1/v-1 = 2*(1/u-1) ↔ u-v = v*(1-u) := by
    constructor <;> intro h
    · field_simp [hv.ne', (hv.trans_le ord).ne'] at h
      nlinarith only [h]
    · field_simp [hv.ne', (hv.trans_le ord).ne']
      nlinarith only [h]
  rw [reciprocal]
  constructor
  · intro zero
    have eqsq : ((u-v)/(1-u))^2 = v^2 := by simpa [zero, H] using scaled r hu hz
    have nonneg := div_nonneg (sub_nonneg.mpr ord) (sub_nonneg.mpr hu.le)
    exact (div_eq_iff denom).mp ((sq_eq_sq₀ nonneg hv.le).mp eqsq)
  · intro eq
    have hsq : H u v = v^2 := by unfold H; rw [(div_eq_iff denom).mpr eq]
    have zero : (1-H u v)*z = 0 := by rw [(inverse r hu hz).1, hsq, sub_self]
    exact (mul_eq_zero.mp zero).resolve_left (sub_pos.mpr (h_lt_one r hu hz hv ord)).ne'

theorem half_third {a z : ℝ} (r : Equations (1/2) (1/3) a z) (hz : z < 1) :
    z = 0 ∧ a = 1 := by
  obtain ⟨mass, target⟩ := inverse r (by norm_num) hz
  norm_num [H] at mass target
  constructor <;> linarith

end OPH.TwoAngleRecoil
