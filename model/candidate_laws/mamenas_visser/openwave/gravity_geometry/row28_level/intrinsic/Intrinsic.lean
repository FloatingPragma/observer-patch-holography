import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.Intrinsic

/-- A strict price grid has no entry in an adjacent open gap or below its base. -/
theorem no_grid_root (x : ℕ → ℝ) (mono : StrictMono x) (small large : ℝ)
    (hsmall : small < x 0) (below : x 201 < large) (above : large < x 202)
    (k : ℕ) : x k ≠ small ∧ x k ≠ large := by
  constructor
  · exact ne_of_gt (lt_of_lt_of_le hsmall (mono.monotone (Nat.zero_le k)))
  · obtain hk | hk : k ≤ 201 ∨ 202 ≤ k := by omega
    · exact ne_of_lt (lt_of_le_of_lt (mono.monotone hk) below)
    · exact ne_of_gt (lt_of_lt_of_le above (mono.monotone hk))

/-- An extensive storage density and an extensive area cannot isolate a size. -/
theorem same_density (cells c a : ℝ) (h : 0 < cells) :
    cells * c = cells * a ↔ c = a :=
  mul_right_inj' (ne_of_gt h)

/-- Conditional probabilities along a finite quiet history need no independence. -/
theorem quiet_path (ps : List ℝ) (h : ∀ p ∈ ps, (1 / 2 : ℝ) ≤ p) :
    (1 / 2 : ℝ) ^ ps.length ≤ ps.prod := by
  induction ps with
  | nil => simp
  | cons p rest ih =>
    have hp : (1/2 : ℝ) ≤ p := h p (by simp)
    have hr := ih (by intro v hv; exact h v (by simp [hv]))
    simpa [pow_succ, mul_comm] using
      (mul_le_mul hp hr (by positivity : (0 : ℝ) ≤ (1 / 2 : ℝ) ^ rest.length)
        (by linarith : 0 ≤ p))

/-- A common reachable receiver record makes exact recovery imply a singleton code. -/
theorem common_record {Msg Obs : Type*} (R : Msg → Obs → Prop) (blank : Obs)
    (possible : ∀ m, R m blank) (decode : Obs → Msg)
    (exact_read : ∀ m y, R m y → decode y = m) (m n : Msg) : m = n :=
  (exact_read m blank (possible m)).symm.trans (exact_read n blank (possible n))

assert_no_sorry no_grid_root
assert_no_sorry same_density
assert_no_sorry quiet_path
assert_no_sorry common_record

end MamenasVisser.Intrinsic
