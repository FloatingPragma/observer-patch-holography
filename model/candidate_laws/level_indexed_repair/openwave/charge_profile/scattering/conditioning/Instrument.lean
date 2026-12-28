import Mathlib

/-! The resident sign is a finite observational quotient. Preparation weights
are arbitrary. A branch can update the whole underlying record arbitrarily
provided the recorded outcome and restored sign satisfy the measured laws. -/
namespace OPH.ResidentInstrument

open scoped Classical

abbrev Sign := ZMod 3
abbrev Effect := Sign → ℝ

/-- A set of accepted signs acts as an unnormalized selective operation. -/
noncomputable def screen (E : Set Sign) (f : Effect) (s : Sign) : ℝ := by
  classical
  exact if s ∈ E then f s else 0

/-- An observable defined by the entire paid clock record can supply the
filter. Only its acceptance and the output sign need to factor through
the initial sign. No injectivity or invariance of hidden history is assumed. -/
theorem branch {H : Type*} [Fintype H] (w : H → ℝ)
    (before after : H → Sign) (keep : H → Bool) (E : Set Sign) (f : Effect)
    (report : ∀ i, keep i = true ↔ before i ∈ E)
    (restore : ∀ i, keep i = true → after i = before i) :
    (∑ i, if keep i then w i * f (after i) else 0) =
      ∑ i, w i * screen E f (before i) := by
  classical
  apply Finset.sum_congr rfl
  intro i _
  by_cases k : keep i = true
  · simp [k, restore i k, screen, (report i).mp k]
  · have outside : before i ∉ E := fun h => k ((report i).mpr h)
    simp [k, screen, outside]

/-- In the Boolean sign algebra, testing E then F is testing their
intersection. In particular a second E on its accepted branch always succeeds. -/
theorem sequential (E F : Set Sign) (f : Effect) :
    screen E (screen F f) = screen (E ∩ F) f := by
  classical
  funext s
  by_cases e : s ∈ E <;> by_cases h : s ∈ F <;> simp [screen, e, h]

theorem certain_state {H : Type*} [Fintype H] (w : H → ℝ) (s : H → Sign)
    (E : Set Sign) (certain : ∀ i, w i ≠ 0 → s i ∈ E) (f : Effect) :
    (∑ i, w i * screen E f (s i)) = ∑ i, w i * f (s i) := by
  classical
  apply Finset.sum_congr rfl
  intro i _
  by_cases z : w i = 0
  · simp [z]
  · simp [screen, certain i z]

/-- The probabilities of disjoint outcomes sum, including after weighting
by any subsequent real-valued function of the selected sign. -/
theorem disjoint_add (E F : Set Sign) (h : Disjoint E F) (f : Effect) (s : Sign) :
    screen (E ∪ F) f s = screen E f s + screen F f s := by
  classical
  have apart := Set.disjoint_left.mp h
  by_cases e : s ∈ E <;> by_cases v : s ∈ F
  · exact (apart e v).elim
  all_goals simp [screen, e, v]

/-- Postselection divides by the probability of a positive branch. -/
theorem normalize {H : Type*} [Fintype H] (v : H → ℝ) (f : H → ℝ)
    (positive : 0 < ∑ i, v i) :
    (∑ i, v i / (∑ j, v j)) = 1 ∧
    (∑ i, (v i / (∑ j, v j)) * f i) =
      (∑ i, v i * f i) / (∑ i, v i) := by
  classical
  constructor
  · rw [← Finset.sum_div]
    exact div_self (ne_of_gt positive)
  · simp_rw [div_mul_eq_mul_div₀]
    rw [Finset.sum_div]

/-- At zero branch weight every weighted continuation contributes zero;
the instrument assigns no normalized posterior to that branch. -/
theorem null_branch {H : Type*} [Fintype H] (v : H → ℝ)
    (nonneg : ∀ i, 0 ≤ v i) (empty : ∑ i, v i = 0) (f : H → ℝ) :
    (∑ i, v i * f i) = 0 := by
  classical
  apply Finset.sum_eq_zero
  intro i _
  have upper := Finset.single_le_sum (f := v) (fun j _ => nonneg j) (Finset.mem_univ i)
  rw [empty] at upper
  rw [le_antisymm upper (nonneg i), zero_mul]

/-- The measured k-turn programs pull a later sign reading back by s↦s+k. -/
def turn (k : Sign) (f : Effect) (s : Sign) := f (s+k)

theorem turn_composes (k l : Sign) (f : Effect) :
    turn k (turn l f) = turn (k+l) f := by
  funext s
  simp [turn, add_assoc]

theorem turn_reverses (k : Sign) (f : Effect) : turn k (turn (-k) f) = f := by
  rw [turn_composes]
  funext s
  simp [turn]

/-- When a coarse answer controls the next action, each sign responds
according to the public answer. The value on a retained branch can
change if the subsequent program is an active turn. -/
theorem feedback (E : Set Sign) (k l : Sign) (f : Effect) (s : Sign) :
    screen E (turn k f) s + screen Eᶜ (turn l f) s =
      (if s ∈ E then f (s+k) else f (s+l)) := by
  classical
  by_cases mem : s ∈ E <;> simp [screen, turn, mem]

/-- The installed feedback adds one on accepted nonzero signs. If its
returned bit is discarded, two initially distinct signs give the same
final sign. Keeping that bit allows complete recovery. -/
def afterReport (s : Sign) : Sign := if s = 0 then s else s+1

def accepted (s : Sign) : Bool := decide (s ≠ 0)

theorem feedback_collision : afterReport (-1) = afterReport 0 ∧ (-1 : Sign) ≠ 0 := by
  decide

theorem feedback_decoded (s : Sign) :
    (if accepted s then afterReport s - 1 else afterReport s) = s := by
  by_cases h : s = 0 <;> simp [accepted, afterReport, h]

end OPH.ResidentInstrument
