import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-!
Strict repair produces one of each weak product. The listener traces are
taken in arbitrary common instrument units, relative to a vacant end.
No stock's charge is assigned an integer or rational value.
-/
namespace ReciprocalSeam.TwoListeners

/-- At free update 2 the two rows of the response, in native scale,
read 1/81 of two distinct source coordinates. -/
theorem two_responses (u l a b x y : ℝ)
    (first : 81 * x = a) (second : 81 * y = b)
    (ha : a = u ∨ a = l) (hb : b = u ∨ b = l)
    (separation : x ≠ y) :
    (u = 81 * x ∧ l = 81 * y) ∨ (l = 81 * x ∧ u = 81 * y) := by
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
  · exact False.elim (separation (by linarith))
  · exact .inl ⟨first.symm, second.symm⟩
  · exact .inr ⟨first.symm, second.symm⟩
  · exact False.elim (separation (by linarith))

/-- The zero is observed. Nonzero size and absolute gain need no prior assignment.
An equal split is impossible on either outcome of this conserved conversion. -/
theorem whole (u l a b x d : ℝ)
    (first : 81 * x = a) (second : 81 * (0 : ℝ) = b)
    (ha : a = u ∨ a = l) (hb : b = u ∨ b = l)
    (nonzero : x ≠ 0) (conserved : u + l = d) :
    d = 81 * x ∧ ((u = d ∧ l = 0) ∨ (l = d ∧ u = 0)) ∧
      u ≠ d / 2 ∧ l ≠ d / 2 := by
  rcases two_responses u l a b x 0 first second ha hb nonzero with h | h
  · obtain ⟨hu, hl⟩ := h
    exact ⟨by linarith, .inl ⟨by linarith, by linarith⟩,
      fun e => nonzero (by linarith), fun e => nonzero (by linarith)⟩
  · obtain ⟨hl, hu⟩ := h
    exact ⟨by linarith, .inr ⟨by linarith, by linarith⟩,
      fun e => nonzero (by linarith), fun e => nonzero (by linarith)⟩

/-- A quiet contact, field step or full stock permutation preserves the
pair's two contributions. Allow arbitrary new positions and disjoint rims.
Each rim uses the additive excess with all spectators removed. -/
theorem disjoint_rims {V : Type*} [DecidableEq V]
    (A B : Finset V) (p q : V) (u l d : ℝ)
    (separate : Disjoint A B)
    (identified : (u = d ∧ l = 0) ∨ (l = d ∧ u = 0)) :
    let read := fun S : Finset V => (if p ∈ S then u else 0) + (if q ∈ S then l else 0)
    (read A = 0 ∨ read A = d) ∧ (read B = 0 ∨ read B = d) ∧
    (read A = 0 ∨ read B = 0) := by
  have h := Finset.disjoint_left.mp separate
  rcases identified with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · by_cases hp : p ∈ A
    · simp [hp, h hp]
    · by_cases hb : p ∈ B <;> simp [hp, hb]
  · by_cases hq : q ∈ A
    · simp [hq, h hq]
    · by_cases hb : q ∈ B <;> simp [hq, hb]

/-- Even an unknown common offset cannot convert two different readings
into identical halves. The zero premise is needed for the stronger claim. -/
theorem unequal_after_shift (u l t d : ℝ) (different : u ≠ l) :
    ¬ (u + t = d / 2 ∧ l + t = d / 2) := by
  rintro ⟨h1, h2⟩
  exact different (by linarith)

/-- Four independent rows certify the whole observable part of the chart.
Coordinates a,b,c,d are the four visible vacancy transfers in source order.
The inputs are the two numerators at update 2 and the first at updates 4,8. -/
theorem inverse (a b c d : ℝ)
    (x : a = -3) (y : d = 0)
    (z : 526 * a + b - 46 * d = -1581)
    (w : -2580111 * a + 454228 * b + 6 * c - 1101715 * d = 6377631) :
    a = -3 ∧ b = -3 ∧ c = -3 ∧ d = 0 := by
  exact ⟨x, by linarith, by linarith, y⟩

#print axioms two_responses
#print axioms whole
#print axioms unequal_after_shift
#print axioms disjoint_rims
#print axioms inverse

end ReciprocalSeam.TwoListeners
