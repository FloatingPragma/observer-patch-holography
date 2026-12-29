import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Conditional comparison of real outlet gains with protected ternary
readings. Exact reduction in the same unit is an experimental hypothesis. -/
namespace OPH.CompatibleLift

def Residue (x : ℝ) (r : ℤ) : Prop := ∃ n : ℤ, x = (r : ℝ) + 3 * (n : ℝ)

/-- Once K+J=8 is known, either one of the two residues predicts the other. -/
theorem other_outlet {k j : ℝ} (sum : k + j = 8) : Residue k 2 ↔ Residue j 0 := by
  constructor <;> rintro ⟨n, hn⟩ <;> refine ⟨2 - n, ?_⟩ <;> push_cast at * <;> linarith

/-- A real calibration is compatible precisely at a=6+9n. -/
theorem compatible {a k j : ℝ} (gain : 3 * k = a) (sum : k + j = 8) :
    (Residue k 2 ∧ Residue j 0) ↔ ∃ n : ℤ, a = 6 + 9 * (n : ℝ) := by
  constructor
  · rintro ⟨⟨n, hn⟩, _⟩
    exact ⟨n, by push_cast at hn; linarith⟩
  · rintro ⟨n, hn⟩
    have hk : Residue k 2 := ⟨n, by push_cast; linarith⟩
    exact ⟨hk, (other_outlet sum).mp hk⟩

/-- The least possible peak is 5, reached only by K=5 and J=3 (n=1). -/
theorem peak {a k j : ℝ} (n : ℤ) (lift : a = 6 + 9 * (n : ℝ))
    (gain : 3 * k = a) (sum : k + j = 8) :
    5 ≤ max |k| |j| ∧ (max |k| |j| = 5 ↔ n = 1) := by
  have left : k ≤ max |k| |j| := (le_abs_self k).trans (le_max_left _ _)
  have right : j ≤ max |k| |j| := (le_abs_self j).trans (le_max_right _ _)
  have unique (h : max |k| |j| ≤ 5) : n = 1 := by
    have lo : (0 : ℝ) < n := by linarith
    have hi : (n : ℝ) < 2 := by linarith
    have l : 0 < n := by exact_mod_cast lo
    have u : n < 2 := by exact_mod_cast hi
    omega
  have attained (h : n = 1) : max |k| |j| = 5 := by
    subst n
    norm_num at lift
    have hk : k = 5 := by linarith
    have hj : j = 3 := by linarith
    norm_num [hk, hj]
  constructor
  · by_contra! h
    exact (ne_of_lt h) (attained (unique h.le))
  · exact ⟨fun h => unique h.le, attained⟩

/-- Nonnegative external gains L=a and R=21−a leave two calibrations. -/
theorem nonnegative_outlets {a : ℝ} (n : ℤ) (lift : a = 6 + 9 * (n : ℝ)) :
    (0 ≤ a ∧ 0 ≤ 21 - a) ↔ a = 6 ∨ a = 15 := by
  constructor
  · rintro ⟨hL, hR⟩
    have lo : (-1 : ℝ) < n := by linarith
    have hi : (n : ℝ) < 2 := by linarith
    have l : -1 < n := by exact_mod_cast lo
    have u : n < 2 := by exact_mod_cast hi
    rcases (show n = 0 ∨ n = 1 by omega) with rfl | rfl <;> norm_num at lift <;> simp [lift]
  · rintro (rfl | rfl) <;> norm_num

end OPH.CompatibleLift
