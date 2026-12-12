import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Two local alphabets of sizes 2 and 3. The order of patch costs under
lossless coding and addition for disjoint copies are hypotheses. -/
namespace OPH.RimCapacity
open Real

set_option exponentiation.threshold 2000 in
set_option maxRecDepth 4096 in
/-- A finite test uses only the two specified comparisons. -/
theorem finite_window {a b : ℝ} (ha : 0 < a)
    (lo : (2:ℕ)^1054 ≤ 3^665 → 1054*a ≤ 665*b)
    (hi : (3:ℕ)^971 ≤ 2^1539 → 971*b ≤ 1539*a) :
    1054/665 ≤ b/a ∧ b/a ≤ 1539/971 := by
  have hl := lo (by decide)
  have hu := hi (by decide)
  constructor
  · apply (le_div_iff₀ ha).mpr
    linarith
  · apply (div_le_iff₀ ha).mpr
    linarith

theorem decimal_window {r : ℝ} (w : 1054/665 ≤ r ∧ r ≤ 1539/971) :
    1.5849624 < r ∧ r < 1.584964 := by
  constructor <;> linarith [w.1, w.2]

private theorem squeeze (r s : ℝ) (hr : 0 ≤ r)
    (lo : ∀ m n : ℕ, (m:ℝ) ≤ n*r → (m:ℝ) ≤ n*s)
    (hi : ∀ m n : ℕ, (n:ℝ)*r ≤ m → (n:ℝ)*s ≤ m) :
    s = r := by
  rcases lt_trichotomy s r with h | h | h
  · obtain ⟨n,hn⟩ := exists_nat_gt (1/(r-s))
    have gap := (div_lt_iff₀ (sub_pos.mpr h)).mp hn
    have le := lo _ n (Nat.floor_le (show 0 ≤ (n:ℝ)*r by positivity))
    linarith [Nat.lt_floor_add_one ((n:ℝ)*r)]
  · exact h
  · obtain ⟨n,hn⟩ := exists_nat_gt (1/(s-r))
    have gap := (div_lt_iff₀ (sub_pos.mpr h)).mp hn
    have ge := hi (⌊(n:ℝ)*r⌋₊+1) n (by
      push_cast
      exact (Nat.lt_floor_add_one _).le)
    push_cast at ge
    linarith [Nat.floor_le (show 0 ≤ (n:ℝ)*r by positivity)]

/-- Additive surplus costs a,b per disjoint patch. Every binary versus
ternary block embedding respects cost, in both directions. -/
theorem ratio {a b : ℝ} (ha : 0 < a)
    (lo : ∀ m n : ℕ, 2^m ≤ (3:ℕ)^n → (m:ℝ)*a ≤ n*b)
    (hi : ∀ m n : ℕ, 3^n ≤ (2:ℕ)^m → (n:ℝ)*b ≤ m*a) :
    b/a = log 3 / log 2 := by
  have h2 : 0 < log 2 := log_pos (by norm_num)
  have h3 : 0 < log 3 := log_pos (by norm_num)
  apply squeeze _ _ (by positivity)
  · intro m n h
    rw [← mul_div_assoc, le_div_iff₀ h2] at h
    rw [← mul_div_assoc, le_div_iff₀ ha]
    apply lo
    rw [← Nat.cast_le (α := ℝ)]
    push_cast
    rw [← log_le_log_iff (by positivity) (by positivity), log_pow, log_pow]
    exact h
  · intro m n h
    rw [← mul_div_assoc, div_le_iff₀ h2] at h
    rw [← mul_div_assoc, div_le_iff₀ ha]
    apply hi
    rw [← Nat.cast_le (α := ℝ)]
    push_cast
    rw [← log_le_log_iff (by positivity) (by positivity), log_pow, log_pow]
    exact h

assert_no_sorry finite_window
assert_no_sorry decimal_window
assert_no_sorry ratio
end OPH.RimCapacity
