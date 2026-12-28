import Mathlib.Tactic

/-! On an odd flux grid of order `M`, the centered representative `r`
obeys `2*|r| < M`. The actual integer charge `q` can be arbitrarily large.
This proof takes congruence and the same finite sampling weights as inputs.
It does not attach a native residue or a field-energy reading to that charge. -/

namespace OPH.FluxPhaseMoment

def gap (M r : ℤ) : ℤ := M^2 - 2*M*|r|

theorem gap_pos {M r : ℤ} (center : 2*|r| < M) : 0 < gap M r := by
  have pos : 0 < M := by linarith [abs_nonneg r]
  have diff : 0 < M-2*|r| := by linarith
  unfold gap
  nlinarith only [mul_pos pos diff]

/-- Any other representative of the same residue costs at least one gap. -/
theorem lift_gap {M q r : ℤ} (center : 2*|r| < M) (same : M ∣ q-r) (other : q ≠ r) :
    gap M r ≤ q^2-r^2 := by
  have pos : 0 < M := by linarith [abs_nonneg r]
  obtain ⟨k, hk⟩ := same
  have kn : k ≠ 0 := by
    rintro rfl
    simp at hk
    exact other (sub_eq_zero.mp hk)
  have kabs : 1 ≤ |k| := by have h := abs_pos.mpr kn; omega
  have lower : M ≤ |q-r| := by
    rw [hk, abs_mul, abs_of_pos pos]
    simpa using mul_le_mul_of_nonneg_left kabs pos.le
  have tri : |q-r| ≤ |q|+|r| := by simpa [sub_eq_add_neg] using abs_add_le q (-r)
  have dist : M-|r| ≤ |q| := by linarith
  have base : 0 ≤ M-|r| := by linarith [abs_nonneg r]
  have sq := (sq_le_sq₀ base (abs_nonneg q)).mpr dist
  unfold gap
  nlinarith only [sq, sq_abs q, sq_abs r]

theorem centered_unique {M x y : ℤ} (hx : 2*|x| < M) (hy : 2*|y| < M)
    (same : M ∣ x-y) : x = y := by
  by_contra different
  have reverse : M ∣ y-x := by simpa only [neg_sub] using (dvd_neg.mpr same)
  linarith only [lift_gap hy same different, lift_gap hx reverse (Ne.symm different), gap_pos hx, gap_pos hy]

/-- The nearest different representative attains that extra squared cost. -/
theorem attained {M r : ℤ} (center : 2*|r| < M) :
    ∃ q : ℤ, q ≠ r ∧ M ∣ q-r ∧ q^2-r^2 = gap M r := by
  have pos : 0 < M := by linarith [abs_nonneg r]
  by_cases hr : 0 ≤ r
  · refine ⟨r-M, by omega, ⟨-1, by ring⟩, ?_⟩
    rw [gap, abs_of_nonneg hr]
    ring
  · refine ⟨r+M, by omega, ⟨1, by ring⟩, ?_⟩
    rw [gap, abs_of_neg (lt_of_not_ge hr)]
    ring

def aliasCost (M q r : ℤ) : ℤ := if q = r then 0 else gap M r

private theorem point_budget {M q r : ℤ} (hc : 2*|r| < M) (hd : M ∣ q-r) :
    0 ≤ aliasCost M q r ∧ aliasCost M q r ≤ q^2-r^2 := by
  by_cases h : q = r
  · simp [aliasCost, h]
  · simpa [aliasCost, h] using And.intro (gap_pos hc).le (lift_gap hc hd h)

variable {ι : Type*} (s : Finset ι) (w : ι → ℝ) (q r : ι → ℤ) (M : ℤ)

noncomputable def moment (a : ι → ℤ) : ℝ := ∑ i ∈ s, w i*(a i : ℝ)^2

variable (hw : ∀ i ∈ s, 0 ≤ w i) (hc : ∀ i ∈ s, 2*|r i| < M)
variable (hd : ∀ i ∈ s, M ∣ q i-r i)
include hw hc hd

/-- Grouping the left sum by `r` gives gap times the misassigned weight
in each residue. Normalization is optional; both sides are homogeneous. -/
theorem joint_budget :
    (∑ i ∈ s, w i*(aliasCost M (q i) (r i) : ℝ)) ≤ moment s w q - moment s w r := by
  unfold moment
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h : (aliasCost M (q i) (r i) : ℝ) ≤ (q i : ℝ)^2-(r i : ℝ)^2 := by
    exact_mod_cast (point_budget (hc i hi) (hd i hi)).2
  simpa only [mul_sub] using mul_le_mul_of_nonneg_left h (hw i hi)

/-- Even an upper moment bound at the centered minimum resolves every
occupied charge, without any upper bound on individual charges. -/
theorem upper_at_minimum (upper : moment s w q ≤ moment s w r) :
    ∀ i ∈ s, 0 < w i → q i = r i := by
  have budget := joint_budget s w q r M hw hc hd
  have nn (i) (hi : i ∈ s) : 0 ≤ w i*(aliasCost M (q i) (r i) : ℝ) := by
    apply mul_nonneg (hw i hi)
    exact_mod_cast (point_budget (hc i hi) (hd i hi)).1
  have zero : (∑ i ∈ s, w i*(aliasCost M (q i) (r i) : ℝ)) = 0 := by
    linarith only [budget, upper, Finset.sum_nonneg nn]
  intro i hi bright
  have term := (Finset.sum_eq_zero_iff_of_nonneg nn).mp zero i hi
  have noCost := (mul_eq_zero.mp term).resolve_left bright.ne'
  by_contra apart
  have positive : (0 : ℝ) < gap M (r i) := by exact_mod_cast gap_pos (hc i hi)
  rw [aliasCost, if_neg apart] at noCost
  linarith

end OPH.FluxPhaseMoment
