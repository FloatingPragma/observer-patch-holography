import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! An exterior sharp release uses one calibrated initial chord and the
cross ranges from its two ends after a single ordinary step. -/
namespace OPH.EinsteinBranch.FullRelayRange

noncomputable def release {ι : Type*} (edges : Finset ι) (cross : ι → ℝ)
    (chord degree : ℝ) : ℝ :=
  ((∑ i ∈ edges, (cross i)^2) - degree) / chord^2 - degree

/-- A fixed chord converts ordered positive cross ranges into an ordered
exterior release. The result holds for paths with arbitrary switching. -/
theorem fixed_chord {ι : Type*} (edges : Finset ι) (new old : ι → ℝ)
    (chord degree : ℝ) (hc : 0 < chord)
    (ranges : ∀ i ∈ edges, 0 ≤ new i ∧ new i ≤ old i) :
    release edges new chord degree ≤ release edges old chord degree := by
  have h : ∑ i ∈ edges, (new i)^2 ≤ ∑ i ∈ edges, (old i)^2 :=
    Finset.sum_le_sum fun i hi => by
      obtain ⟨h0,h1⟩ := ranges i hi
      exact pow_le_pow_left₀ h0 h1 2
  unfold release
  exact sub_le_sub_right (div_le_div_of_nonneg_right (sub_le_sub_right h _) (sq_pos_of_pos hc).le) _

/-- At a common positive chord, an inward change is strict precisely when
a cross range shortens. Every unmeasured path may compete for the minimum. -/
theorem strict_iff {ι : Type*} (edges : Finset ι) (new old : ι → ℝ)
    (chord degree : ℝ) (hc : 0 < chord)
    (ranges : ∀ i ∈ edges, 0 ≤ new i ∧ new i ≤ old i) :
    release edges new chord degree < release edges old chord degree ↔
      ∃ i ∈ edges, new i < old i := by
  constructor
  · intro h
    by_contra! none
    have eq : ∑ i ∈ edges, (new i)^2 = ∑ i ∈ edges, (old i)^2 :=
      Finset.sum_congr rfl fun i hi => by rw [le_antisymm (ranges i hi).2 (none i hi)]
    simp only [release, eq, lt_self_iff_false] at h
  · intro witness
    have h : ∑ i ∈ edges, (new i)^2 < ∑ i ∈ edges, (old i)^2 := by
      apply Finset.sum_lt_sum
      · exact fun i hi => pow_le_pow_left₀ (ranges i hi).1 (ranges i hi).2 2
      · obtain ⟨i,hi,lt⟩ := witness
        exact ⟨i, hi, by nlinarith [(ranges i hi).1, mul_pos (sub_pos.mpr lt) (show 0 < old i + new i by linarith [(ranges i hi).1])]⟩
    unfold release
    exact sub_lt_sub_right (div_lt_div_of_pos_right (sub_lt_sub_right h _) (sq_pos_of_pos hc)) _

assert_no_sorry fixed_chord
assert_no_sorry strict_iff
#print axioms fixed_chord
#print axioms strict_iff

end OPH.EinsteinBranch.FullRelayRange
