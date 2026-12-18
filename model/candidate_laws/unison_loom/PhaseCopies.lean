import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A shared loop that can be changed must be reachable at each
holder. The hypotheses specify what one change can affect. The
word cube is conditional on continuation for every assignment. -/
namespace Loom.PhaseCopies

theorem cube {E A : Type} [Fintype E] (f : (E → Bool) → A)
    (step : ∀ e : E, ∀ x y : E → Bool, (∀ i, i ≠ e → x i = y i) → f x = f y)
    (x y : E → Bool) : f x = f y := by
  classical
  have visit (s : Finset E) (u : E → Bool) (h : ∀ i, i ∉ s → u i = y i) :
      f u = f y := by
    induction s using Finset.induction_on generalizing u with
    | empty =>
      have eq : u = y := funext fun i => h i (by simp)
      rw [eq]
    | @insert e s _ ih =>
      let v : E → Bool := fun i => if i = e then y i else u i
      have one : f u = f v := step e u v (by intro i ne; simp [v, ne])
      rw [one]
      apply ih
      intro i hi
      by_cases he : i = e
      · simp [v, he]
      · simp [v, he, h i (by simp [hi, he])]
  exact visit Finset.univ x (by simp)

-- If each source misses even one holder of each common reading,
-- an effect cannot depend on any part of the fresh word.
theorem copies {E H C A : Type} [Fintype E]
    (owns : H → C → Prop) (reach : E → H → Prop)
    (record : (E → Bool) → H → C → A) (shared : (E → Bool) → C → A)
    (same : ∀ x h c, owns h c → record x h c = shared x c)
    (far : ∀ e c, ∃ h, owns h c ∧ ¬ reach e h)
    (locality : ∀ e h c, ¬ reach e h → ∀ x y : E → Bool,
      (∀ i, i ≠ e → x i = y i) → record x h c = record y h c)
    (x y : E → Bool) : shared x = shared y := by
  apply cube shared _ x y
  intro e u v change
  funext c
  obtain ⟨h, owned, remote⟩ := far e c
  rw [← same u h c owned, ← same v h c owned]
  exact locality e h c remote u v change

-- Radius at emission in units of c/H. D is the upper light budget.
theorem inner {r s C u d D : ℝ} (hc : 0 < C) (hd : 0 ≤ d)
    (path : d ≤ D) (angle : C^2 ≤ 2 - 2*u)
    (sep : d^2 = (r-s)^2 + r*s*(2-2*u)) :
    r ≤ D/C ∨ s ≤ D/C := by
  by_contra! outside
  have hp := le_trans hd path
  have h₁ := (div_lt_iff₀ hc).mp outside.1
  have h₂ := (div_lt_iff₀ hc).mp outside.2
  have hr : 0 < r := lt_of_le_of_lt (div_nonneg hp hc.le) outside.1
  have hs : 0 < s := lt_of_le_of_lt (div_nonneg hp hc.le) outside.2
  have big := mul_lt_mul_of_pos_left h₁ (mul_pos hs hc)
  have other := mul_le_mul_of_nonneg_right h₂.le hp
  have h := mul_le_mul_of_nonneg_left angle (mul_pos hr hs).le
  nlinarith only [h, sep, big, other, sq_nonneg (r-s),
    mul_le_mul path path hd hp]

-- At least one small-radius home in each disjoint group gives
-- a bound on the number of distinct small-radius homes.
theorem count {I H : Type} [Fintype I] [Fintype H] (group : I → H → Prop)
    (small : H → Prop) [DecidablePred small]
    (apart : ∀ i j h, group i h → group j h → i = j)
    (one : ∀ i, ∃ h, group i h ∧ small h) :
    Fintype.card I ≤ Fintype.card {h // small h} := by
  let picked : I → {h // small h} :=
    fun i => ⟨Classical.choose (one i), (Classical.choose_spec (one i)).2⟩
  apply Fintype.card_le_of_injective picked
  intro i j eq
  have e : (picked i).val = (picked j).val := congrArg Subtype.val eq
  have a : group i (picked i).val := (Classical.choose_spec (one i)).1
  rw [e] at a
  exact apart i j _ a (Classical.choose_spec (one j)).1

assert_no_sorry cube
assert_no_sorry copies
assert_no_sorry inner
assert_no_sorry count

end Loom.PhaseCopies
