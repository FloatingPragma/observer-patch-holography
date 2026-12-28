import Mathlib

namespace OPH.SharedChargeReference

/-- A maximum signed difference identifies both endpoints of the calibrated support. -/
theorem extreme_iff {lo hi r s : ℝ} (hr : lo ≤ r) (hs : s ≤ hi) :
    s - r = hi - lo ↔ r = lo ∧ s = hi := by
  constructor
  · intro h
    constructor <;> linarith
  · rintro ⟨rfl, rfl⟩
    rfl

/-- Two comparisons on one reference. The first pair may have arbitrary joint
weights. The third draw has the enrolled weight independently on selected pairs.
Indexing over a finite type allows coincident charge values. -/
theorem selected_weight {ι : Type*} [Fintype ι] (q : ι → ℝ)
    (w : ι → ℝ) (pair : ι → ι → ℝ) (lo hi z : ℝ)
    (bounds : ∀ i, lo ≤ q i ∧ q i ≤ hi) :
    (∑ r, ∑ s, if q s - q r = hi - lo then
        pair r s * (∑ t, if q t - q r = z then w t else 0) else 0) =
    (∑ r, ∑ s, if q s - q r = hi - lo then pair r s else 0) *
      (∑ t, if q t = lo + z then w t else 0) := by
  classical
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro r _
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro s _
  by_cases h : q s - q r = hi - lo
  · have hr := ((extreme_iff (bounds r).1 (bounds s).2).mp h).1
    have eqv (t : ι) : q t - q r = z ↔ q t = lo + z := by rw [hr]; constructor <;> intro he <;> linarith
    simp only [if_pos h, eqv]
  · simp [h]

/-- A threshold comparison with bounded readout error and a certified gap
separates genuine endpoint pairs from every competing pair. -/
theorem separated {d R gap read err : ℝ} (hg : 2*err < gap)
    (hread : |read-d| ≤ err) (alternatives : d = R ∨ d ≤ R-gap) :
    R-gap/2 < read ↔ d = R := by
  have hb := abs_le.mp hread
  rcases alternatives with hit | miss
  · simp only [hit, iff_true]
    linarith
  · constructor
    · intro h
      linarith
    · intro h
      have he := abs_nonneg (read-d)
      linarith

end OPH.SharedChargeReference
