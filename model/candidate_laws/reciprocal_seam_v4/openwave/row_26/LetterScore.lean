import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Work conditional on any first letter x and retained setting.
The blank lottery (u,v,w) is chosen independently of the second letter.
Both triples use the order same, successor, predecessor. The physical
calibration of three units per mismatch and the entropy slope are inputs. -/

namespace ReciprocalSeam.LetterScore

def Law (a s b : ℝ) : Prop :=
  0 ≤ a ∧ 0 ≤ s ∧ 0 ≤ b ∧ a+s+b = 1

/-- Expected score on a probability row. The same linear map acts
on signed changes of that row when the blank lottery is held fixed. -/
def score (u v w a s b : ℝ) : ℝ :=
  3*((1-u)*a + (1-v)*s + (1-w)*b)

/-- Three sharp calibration rows recover the blank lottery. -/
theorem inverse (u v w : ℝ) :
    u = 1 - score u v w 1 0 0/3 ∧
    v = 1 - score u v w 0 1 0/3 ∧
    w = 1 - score u v w 0 0 1/3 := by
  unfold score
  exact ⟨by ring, by ring, by ring⟩

theorem singleton {u v w : ℝ} (blank : Law u v w) :
    score u v w 0 1 0 = 0 ↔ u = 0 ∧ v = 1 ∧ w = 0 := by
  obtain ⟨hu,hv,hw,hn⟩ := blank
  unfold score
  constructor
  · intro h
    exact ⟨by linarith, by linarith, by linarith⟩
  · rintro ⟨rfl,rfl,rfl⟩
    ring

/-- The zero on the singleton is necessary and sufficient for the
specified score on all conditional tables, one leader at a time. -/
theorem universal {u v w : ℝ} (blank : Law u v w) :
    score u v w 0 1 0 = 0 ↔
    ∀ a s b : ℝ, Law a s b → score u v w a s b = 3*(a+b) := by
  constructor
  · intro h a s b _
    obtain ⟨rfl,rfl,rfl⟩ := (singleton blank).mp h
    unfold score
    ring
  · intro h
    simpa using h 0 1 0 (by unfold Law; norm_num)

/-- A finite error on the singleton bounds the score error on every
probability row. It is attained by the singleton itself. -/
theorem uniform_error {u v w a s b : ℝ} (blank : Law u v w) (row : Law a s b) :
    |score u v w a s b - 3*(a+b)| ≤ score u v w 0 1 0 := by
  obtain ⟨hu,hv,hw,hn⟩ := blank
  obtain ⟨ha,hs,hb,ht⟩ := row
  have hva : 0 ≤ 1-v := by linarith
  unfold score
  apply abs_le.mpr
  constructor
  · linarith only [hn, mul_nonneg hu (show 0 ≤ 1-a by linarith),
      mul_nonneg hw (show 0 ≤ 1-b by linarith), mul_nonneg hva hs]
  · linarith only [mul_nonneg hva (show 0 ≤ 1-s by linarith),
      mul_nonneg hu ha, mul_nonneg hw hb]

/-- L represents ln 2. Normalization and the short entropy derivative
give the balance even for non-angular perturbations. -/
theorem balance {u v w da ds db L H' : ℝ} (blank : Law u v w)
    (silent : score u v w 0 1 0 = 0)
    (normalized : da+ds+db = 0) (entropy : H' = L*ds) :
    H' + L/3 * score u v w da ds db = 0 := by
  obtain ⟨rfl,rfl,rfl⟩ := (singleton blank).mp silent
  rw [entropy]
  unfold score
  linarith only [congrArg (fun x : ℝ => L*x) normalized]

/-- Angular averaging alone cannot distinguish the two cyclic blanks.
The coefficient for the same letter is the only one that survives. -/
theorem angular {u v w : ℝ} (blank : Law u v w) (ds : ℝ) :
    score u v w (-2*ds) ds ds = (9*u-3)*ds := by
  unfold score
  linarith only [congrArg (fun x : ℝ => ds*x) blank.2.2.2]

theorem controls (ds : ℝ) :
    score (1/3) (1/3) (1/3) (-2*ds) ds ds = 0 ∧
    score 1 0 0 (-2*ds) ds ds = 6*ds ∧
    score 0 0 1 (-2*ds) ds ds = -3*ds := by
  unfold score
  exact ⟨by ring, by ring, by ring⟩

assert_no_sorry inverse
assert_no_sorry singleton
assert_no_sorry universal
assert_no_sorry uniform_error
assert_no_sorry balance
assert_no_sorry angular
assert_no_sorry controls

end ReciprocalSeam.LetterScore
