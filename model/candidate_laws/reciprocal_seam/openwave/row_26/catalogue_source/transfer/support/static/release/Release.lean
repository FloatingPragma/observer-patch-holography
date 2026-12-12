import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Release
set_option autoImplicit false

/-- A settled single cannot be part of any strict load pair. -/
theorem consumed (other : Fin 3) :
    ¬ (((1 : Fin 3)=0 ∧ other=2) ∨ ((1 : Fin 3)=2 ∧ other=0)) := by
  simp

/-- Opposite integer preparations cancel the energy change branch by branch. -/
theorem balanced (a : ℝ) :
    ((-1+3*a)^2-(-1)^2+((-2+3*a)^2-(-2)^2))/36 = a*(a-1)/2 := by ring

/-- The charge-weighted arrival statistic on the two timed records. -/
theorem timed :
    ((3:ℝ)+3)/2 - (3+2)/2 = 1/2 := by ring

/-- Updating two endpoints together cannot change any outside record.
The changed set grows through the endpoints only if one already differed. -/
theorem spread {X L : Type*} (a b : X) (u v u' v' : X → L)
    (reached : X → Prop)
    (before : ∀ i, ¬reached i → u i = v i)
    (locality : ∀ i, i ≠ a → i ≠ b → u' i = u i ∧ v' i = v i)
    (matched : u a = v a → u b = v b → u' a = v' a ∧ u' b = v' b)
    (i : X) (h : ¬(reached i ∨ ((i = a ∨ i = b) ∧ (reached a ∨ reached b)))) :
    u' i = v' i := by
  by_cases e : i = a ∨ i = b
  · have x : ¬reached a := fun j => h (.inr ⟨e, .inl j⟩)
    have y : ¬reached b := fun j => h (.inr ⟨e, .inr j⟩)
    obtain ⟨r,s⟩ := matched (before a x) (before b y)
    rcases e with h'|h'
    · rw [h',r]
    · rw [h',s]
  · obtain ⟨r,s⟩ := locality i (fun x => e (.inl x)) (fun y => e (.inr y))
    rw [r,s]
    exact before i (fun j => h (.inl j))

assert_no_sorry spread
assert_no_sorry consumed
assert_no_sorry balanced
assert_no_sorry timed
end ReciprocalSeam.Release
