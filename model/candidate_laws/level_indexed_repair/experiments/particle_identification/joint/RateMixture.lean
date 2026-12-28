import Mathlib.Tactic

/-! Two reduced chiral-rate comparisons on the same finite beam mixture.
In each component `v` is the complex right-hand reference amplitude and `d`
is half the neutral-current mismatch. The signed right weight of a channel
is real. The channels must sample the same components and weights. -/

namespace OPH.JointRateMixture

theorem eliminate_cross_term (S C α β : ℝ) :
    S * (α - β) = α * (S + 2 * β * C) - β * (S + 2 * α * C) := by ring

theorem zero_leakage {S C α β : ℝ} (different : α ≠ β)
    (first : S + 2 * α * C = 0) (second : S + 2 * β * C = 0) : S = 0 := by
  have h := eliminate_cross_term S C α β
  rw [first, second] at h
  exact (mul_eq_zero.mp (by simpa using h)).resolve_right (sub_ne_zero.mpr different)

theorem leakage_error {S C α β ε₁ ε₂ : ℝ}
    (first : |S + 2 * α * C| ≤ ε₁) (second : |S + 2 * β * C| ≤ ε₂) :
    |S| * |α - β| ≤ |α| * ε₂ + |β| * ε₁ := by
  calc
    _ = |α * (S + 2 * β * C) + -(β * (S + 2 * α * C))| := by
      rw [← abs_mul, eliminate_cross_term, sub_eq_add_neg]
    _ ≤ |α * (S + 2 * β * C)| + |-(β * (S + 2 * α * C))| := abs_add_le ..
    _ ≤ _ := by
      rw [abs_neg, abs_mul, abs_mul]
      exact add_le_add (mul_le_mul_of_nonneg_left second (abs_nonneg _))
        (mul_le_mul_of_nonneg_left first (abs_nonneg _))

variable {ι : Type*} (modes : Finset ι) (w : ι → ℝ)

/-- Each squared modulus uses real and imaginary coordinates. The common sum
can represent either a normalized average or a flux. -/
noncomputable def power (x y : ι → ℝ) : ℝ := ∑ i ∈ modes, w i * (x i ^ 2 + y i ^ 2)

noncomputable def crossTerm (vR vI dR dI : ι → ℝ) : ℝ :=
  ∑ i ∈ modes, w i * (vR i * dR i + vI i * dI i)

theorem right_rate (α : ℝ) (vR vI : ι → ℝ) :
    power modes w (fun i => α * vR i) (fun i => α * vI i) = α ^ 2 * power modes w vR vI := by
  unfold power
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem channel_difference (α : ℝ) (vR vI dR dI : ι → ℝ) :
    power modes w (fun i => α * vR i + dR i) (fun i => α * vI i + dI i) -
        power modes w (fun i => α * vR i) (fun i => α * vI i) =
      power modes w dR dI + 2 * α * crossTerm modes w vR vI dR dI := by
  unfold power crossTerm
  rw [← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem positive_component_dark {dR dI : ι → ℝ} (hw : ∀ i ∈ modes, 0 ≤ w i)
    (dark : power modes w dR dI = 0) {i : ι} (inBeam : i ∈ modes) (bright : 0 < w i) :
    dR i = 0 ∧ dI i = 0 := by
  unfold power at dark
  have terms := (Finset.sum_eq_zero_iff_of_nonneg fun k hk => mul_nonneg (hw k hk)
    (add_nonneg (sq_nonneg (dR k)) (sq_nonneg (dI k)))).mp dark
  have h := (mul_eq_zero.mp (terms i inBeam)).resolve_left bright.ne'
  constructor <;> nlinarith [sq_nonneg (dR i), sq_nonneg (dI i)]

end OPH.JointRateMixture
