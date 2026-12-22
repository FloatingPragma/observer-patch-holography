import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Opposed preparations bound a transported hand

These are conditional identities for one analyser on a fixed path.
The free triplet rotation has angle x. The other block contributes an
arbitrary unit complex number (c,s), including the detector's own phase.
No identification of either angle with elapsed proper time is assumed.
-/

namespace UnisonRelay.Watch.Rate

open Real

noncomputable def probability (u v c s : ℝ) : ℝ :=
  ((u+c)^2 + (v+s)^2)/4

/-- The special projection in the hand has a+b=1 and ab=1/5. -/
theorem projection {a b : ℝ} (x : ℝ) (sum : a+b = 1) (weight : 5*a*b = 1) :
    5*((a + b*cos x)^2 + (-b*sin x)^2) = 3 + 2*cos x := by
  calc
    _ = 5*(a+b)^2 + 2*(5*a*b)*(cos x-1) + 5*b^2*(sin x^2 + cos x^2 - 1) := by ring
    _ = _ := by rw [sum, weight, sin_sq_add_cos_sq]; ring

/-- The probability sum eliminates an arbitrary shared relative phase. -/
theorem opposed {u v c s x : ℝ} (unit : c^2+s^2 = 1)
    (triplet : 5*(u^2 + v^2) = 3 + 2*cos x) :
    5*(probability u v c s + probability u v (-c) (-s)) - 4 = cos x := by
  unfold probability
  linarith

/-- Bound a recovered cosine from two calibrated probability intervals. -/
theorem bracket {u v c s x l h L H : ℝ} (unit : c^2+s^2 = 1)
    (triplet : 5*(u^2 + v^2) = 3 + 2*cos x)
    (first : l ≤ probability u v c s ∧ probability u v c s ≤ h)
    (other : L ≤ probability u v (-c) (-s) ∧ probability u v (-c) (-s) ≤ H) :
    5*(l+L)-4 ≤ cos x ∧ cos x ≤ 5*(h+H)-4 := by
  rw [← opposed unit triplet]
  constructor <;> linarith [first.1, first.2, other.1, other.2]

/-- The two opposed contrasts recover the complex product z. -/
theorem quadratures (u v c s : ℝ) :
    probability u v c s - probability u v (-c) (-s) = u*c + v*s ∧
    probability u v s (-c) - probability u v (-s) c = u*s - v*c := by
  unfold probability
  constructor <;> ring

/-- The squared contrast is a check independent of the direct sum. -/
theorem coherence {u v c s : ℝ} (unit : c^2+s^2 = 1) :
    (u*c + v*s)^2 + (u*s - v*c)^2 =
      2*(probability u v c s + probability u v (-c) (-s)) - 1 := by
  unfold probability
  linarith [congrArg (fun y => (u^2 + v^2)*y) unit]

/-- Multiplying by the triplet removes its known phase. -/
theorem relative (u v c s : ℝ) :
    (u*c + v*s)*u - (u*s - v*c)*v = (u^2+v^2)*c ∧
    (u*c + v*s)*v + (u*s - v*c)*u = (u^2+v^2)*s := by
  constructor <;> ring

/-- Three consecutive dwells, with no known initial triplet phase. -/
theorem recurrence (x w : ℝ) :
    cos (x-w) + cos (x+w) = 2*cos x*cos w ∧
    cos (x-w) - cos (x+w) = 2*sin x*sin w := by
  rw [cos_sub, cos_add]
  constructor <;> ring

/-- A nonzero middle cosine distinguishes constant angular increments
on the half turn. The initial angles may differ. -/
theorem unique_step {x y w v : ℝ}
    (left : cos (x-w) = cos (y-v)) (mid : cos x = cos y)
    (right : cos (x+w) = cos (y+v)) (nonzero : cos x ≠ 0)
    (hw : w ∈ Set.Icc 0 π) (hv : v ∈ Set.Icc 0 π) : w = v := by
  have h := (recurrence x w).1
  rw [left, right, (recurrence y v).1, ← mid] at h
  exact injOn_cos hw hv (mul_left_cancel₀ (mul_ne_zero two_ne_zero nonzero) h.symm)

assert_no_sorry projection
assert_no_sorry opposed
assert_no_sorry bracket
assert_no_sorry quadratures
assert_no_sorry coherence
assert_no_sorry relative
assert_no_sorry recurrence
assert_no_sorry unique_step

end UnisonRelay.Watch.Rate
