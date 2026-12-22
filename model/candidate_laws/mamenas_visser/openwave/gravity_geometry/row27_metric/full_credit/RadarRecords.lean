import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace MVRadarRecords

/-- A return composed with the remote private bit recovers it precisely for an even number of leg errors. -/
theorem private_echo (x y f r : Bool) :
    (x ^^ (((x ^^ f) ^^ y) ^^ r)) = (y ^^ (f ^^ r)) := by
  cases x <;> cases y <;> cases f <;> cases r <;> rfl

/-- The columns of a two-hit atom table are the off, background-only, pulse-only, and double-hit frequencies. -/
theorem first_hit_bounds (background_only pulse_only both : ℝ)
    (hb : 0 ≤ background_only) (hp : 0 ≤ pulse_only) (hd : 0 ≤ both) :
    let background := background_only + both
    let combined := background_only + pulse_only + both
    let pulse := pulse_only + both
    max 0 (combined-background) ≤ pulse ∧ pulse ≤ combined := by
  dsimp
  exact ⟨max_le (by linarith) (by linarith), by linarith⟩

/-- Every point of the allowed interval comes from an explicitly nonnegative, normalized atom table. -/
theorem first_hit_sharp {b u p : ℝ} (hbu : b ≤ u) (hu : u ≤ 1)
    (hl : u-b ≤ p) (hh : p ≤ u) :
    0 ≤ 1-u ∧ 0 ≤ u-p ∧ 0 ≤ u-b ∧ 0 ≤ p+b-u ∧
    (1-u)+(u-p)+(u-b)+(p+b-u)=1 ∧
    (u-p)+(p+b-u)=b ∧ (u-b)+(p+b-u)=p ∧
    (u-p)+(u-b)+(p+b-u)=u := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  exact ⟨by ring, by ring, by ring, by ring⟩

/-- When a background click wins or ties, any still-later pulse leaves the entire two-instrument
    public record unchanged. A strict pulse win fixes that coordinate. -/
theorem remask_joint (b₁ b₂ p₁ p₂ q : Nat) (h : b₁ ≤ p₁) (hq : b₁ ≤ q) :
    (min b₁ p₁, min b₂ p₂) = (min b₁ q, min b₂ p₂) := by
  rw [min_eq_left h, min_eq_left hq]

/-- For a real neighbor the two overlap coordinates transform by conjugation. -/
theorem sign_probability_identical (a b : ℝ) :
    (1 - (a^2 + (-b)^2))/2 = (1 - (a^2 + b^2))/2 := by ring

/-- Applying a shared real-linear rotation preserves the conjugacy of the two imaginary halves. -/
theorem turn_imaginary {V : Type*} [AddCommGroup V] [Module ℝ V]
    (r : V →ₗ[ℝ] V) (y : V) : r (-y) = -r y := r.map_neg y

def publicTrace {S I O : Type*} (step : S → I → S) (read : S → I → O) :
    S → List I → List O
  | _, [] => []
  | s, i :: is => read s i :: publicTrace step read (step s i) is

/-- The instrument can retain its complete word. Random seeds can be included in the inputs,
    and controller memory in S. Each record-preserving service therefore preserves all histories. -/
theorem same_public_trace {S I O : Type*} (J : S → S) (step : S → I → S) (read : S → I → O)
    (hs : ∀ s i, step (J s) i = J (step s i)) (hr : ∀ s i, read (J s) i = read s i)
    (s : S) (inputs : List I) :
    publicTrace step read (J s) inputs = publicTrace step read s inputs := by
  induction inputs generalizing s with
  | nil => rfl
  | cons i rest ih => simp [publicTrace, hr, hs, ih]

assert_no_sorry sign_probability_identical
assert_no_sorry turn_imaginary
assert_no_sorry same_public_trace
assert_no_sorry private_echo
assert_no_sorry first_hit_bounds
assert_no_sorry first_hit_sharp
assert_no_sorry remask_joint

end MVRadarRecords
