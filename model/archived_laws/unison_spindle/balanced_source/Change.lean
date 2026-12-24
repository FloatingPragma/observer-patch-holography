import Std

/-! The balanced first transaction, unit phase, and control of the
conditional product for independent signs. The detector model and
the analytic bounds on its exponential are hypotheses. -/

namespace Spindle.Balanced
open Lean.Grind

/-- Either orientation and the ordinary input all leave two singles.
The extra gain in the first position is -1, 0 or 1. No odd swap fires. -/
theorem first (a b : Nat) (balanced : a+b = 2) (winner : Nat) :
    (a+b)/2 + (a+b)%2 * winner = 1 ∧
    (a+b)%2 = 0 ∧ (-1 : Int) ≤ 1 - (a : Int) ∧ 1 - (a : Int) ≤ 1 := by
  rw [balanced]
  grind

/-- A hand with no crossing is a composition of local transformations.
The other links may vary without restriction. -/
def follow {W : Type} (carry : Nat → W → W) (w : W) :
    List ((W → W) × Option Nat) → W
  | [] => w
  | (pulse, none) :: rest => follow carry (pulse w) rest
  | (pulse, some e) :: rest => follow carry (carry e (pulse w)) rest

theorem same {W : Type} (a b : Nat → W → W) (w : W)
    (path : List ((W → W) × Option Nat))
    (matchOn : ∀ s ∈ path, ∀ e, s.2 = some e → a e = b e) :
    follow a w path = follow b w path := by
  induction path generalizing w with
  | nil => rfl
  | cons s rest ih =>
    have h := ih (matchOn := fun t ht => matchOn t (by simp [ht]))
    obtain ⟨f, _ | e⟩ := s
    · exact h (f w)
    · have eq := matchOn (f, some e) (by simp) e rfl
      simp only [follow, eq]
      exact h (b e (f w))

variable {F : Type} [CommRing F]

theorem radius (x y c s : F) (unit : c*c+s*s = 1) :
    (c*x-s*y)^2+(s*x+c*y)^2 = x^2+y^2 := by
  have h := congrArg (fun z => z*(x*x+y*y)) unit
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

structure Trial (R : Type) where
  actual : R
  reference : R
  weight : R

def excess (t : Trial F) := t.weight * (t.actual - t.reference)

def mean : List (Trial F) → F
  | [] => 1
  | t :: ts =>
    t.actual * ((1+t.weight*(1-t.reference))*mean ts) +
    (1-t.actual) * ((1-t.weight*t.reference)*mean ts)

def total : List (Trial F) → F
  | [] => 0
  | t :: ts => excess t + total ts

/-- Each contribution bounds a single expected factor. Cancellation of
the sum suffices even when each factor need not have mean at most one. -/
theorem independent (exp : F → F) (zero : exp 0 = 1)
    (add : ∀ x y, exp (x+y) = exp x * exp y)
    (positive : ∀ x, 0 ≤ exp x) (tangent : ∀ x, 1+x ≤ exp x)
    (xs : List (Trial F)) (allowed : ∀ t ∈ xs, 0 ≤ 1+excess t) :
    mean xs ≤ exp (total xs) := by
  induction xs with
  | nil => simp [total, mean, zero]
  | cons t ts ih =>
    have lower := allowed t (by simp)
    have rest := ih (fun s hs => allowed s (by simp [hs]))
    have m := OrderedRing.mul_nonneg lower (show 0 ≤ exp (total ts)-mean ts by grind)
    have n := OrderedRing.mul_nonneg
      (show 0 ≤ exp (excess t)-(1+excess t) by have := tangent (excess t); grind)
      (positive (total ts))
    rw [total, add, mean]
    unfold excess at *
    grind

end Spindle.Balanced
