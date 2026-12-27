import Mathlib.Data.Real.Basic

/-!
# Nine paid events admit no faithful chart with one direction of space

**What is read.** Nine events of the books of one run, numbered `0` to `8`, and for each pair of
them whether a paid path leads from the first to the second. The relation is stored as nine
masks: bit `a` of `masks[b]` is set exactly when `a = b` or a paid path leads from the event `a`
to the event `b`.

**What is assumed.** A chart with one direction of space gives each event two real null
coordinates, and one event precedes another exactly when both coordinates are weakly ordered
(`PairPre`). A faithful chart represents every paid path and every absence of a paid path
(`Faithful`). The reading of an absent paid path as a spacelike separation is a premise of the
statement.

**What follows.** Two events that are each unordered with a third event and are ordered with
one another lie on one side of the third in the first null coordinate (`same_side`). Eleven
such steps on the nine events lead from `(f 0).1 < (f 1).1` to `(f 1).1 < (f 0).1`, so no
faithful chart exists (`no_faithful_line`). The statement uses no differentiable worldline, no
fixed velocity of an observer and no numeric chart. The module holds the literal masks and
reads no file. The reconstruction of the masks from the archived books of the run is a script
of the data release.
-/

set_option autoImplicit false

namespace OPH.Receipts.PaidEventLine

/-- The nine events of the certificate. -/
abbrev Event := Fin 9
/-- A point of a chart with one direction of space, given by its two null coordinates. -/
abbrev Point := ℝ × ℝ
/-- Causal precedence in the chart: both null coordinates are weakly ordered. -/
abbrev PairPre (p q : Point) := p.1 ≤ q.1 ∧ p.2 ≤ q.2
/-- Two points of the chart that are unordered in both directions. -/
abbrev Sep (p q : Point) := ¬ PairPre p q ∧ ¬ PairPre q p

/-- The register and the version of the local book of each event, in the order of the masks.
No proof reads this table. -/
def addresses : Array (Nat × Nat) :=
  #[(0, 200), (11, 194), (3, 193), (1, 196), (6, 186), (4, 200), (12, 188), (1, 200), (3, 199)]

/-- The measured relation: bit `a` of `masks[b]` is set exactly when `a = b` or a paid path
leads from the event `a` to the event `b`. -/
def masks : Array Nat := #[1, 2, 5, 11, 279, 303, 479, 143, 263]
/-- The measured relation between two events, read from the masks. -/
abbrev Pre (a b : Event) := masks[b.val]!.testBit a.val = true
/-- Two events with no paid path in either direction. -/
abbrev Independent (a b : Event) := ¬ Pre a b ∧ ¬ Pre b a
/-- Two events with a paid path in one of the two directions. -/
abbrev Comparable (a b : Event) := Pre a b ∨ Pre b a

/-- Two unordered points of the chart differ in the first null coordinate. -/
theorem distinct_first {p q : Point} (h : Sep p q) : p.1 ≠ q.1 := by
  intro he
  rcases le_total p.2 q.2 with hy | hy
  · exact h.1 ⟨he.le, hy⟩
  · exact h.2 ⟨he.ge, hy⟩

/-- If `p` and `q` are each unordered with `k` and ordered with one another, and `p` lies before
`k` in the first null coordinate, then `q` lies before `k` in the first null coordinate. -/
theorem stay_left {p q k : Point} (hp : Sep p k) (hq : Sep q k)
    (hh : PairPre p q ∨ PairPre q p) (h : p.1 < k.1) : q.1 < k.1 := by
  by_contra opposite
  have hx : k.1 ≤ q.1 := le_of_not_gt opposite
  have hy : k.2 < p.2 := lt_of_not_ge (fun m => hp.1 ⟨h.le, m⟩)
  have hz : q.2 < k.2 := lt_of_not_ge (fun m => hq.2 ⟨hx, m⟩)
  rcases hh with hbefore | hafter
  · exact (not_lt_of_ge hbefore.2) (lt_trans hz hy)
  · exact (not_lt_of_ge hx) (lt_of_le_of_lt hafter.1 h)

/-- Two points that are each unordered with `k` and ordered with one another lie on one side of
`k` in the first null coordinate. -/
theorem same_side {p q k : Point} (hp : Sep p k) (hq : Sep q k)
    (hh : PairPre p q ∨ PairPre q p) : p.1 < k.1 ↔ q.1 < k.1 :=
  ⟨stay_left hp hq hh, stay_left hq hp hh.symm⟩

/-- A chart is faithful when its causal precedence equals the measured relation on every pair of
events, paid paths and absences alike. -/
abbrev Faithful (f : Event → Point) := ∀ a b, PairPre (f a) (f b) ↔ Pre a b

/-- No assignment of two real null coordinates to the nine events is faithful to the measured
relation. -/
theorem no_faithful_line : ¬ ∃ f : Event → Point, Faithful f := by
  rintro ⟨f, faithful⟩
  have sep (a b : Event) (h : Independent a b) : Sep (f a) (f b) :=
    ⟨fun k => h.1 ((faithful a b).mp k), fun k => h.2 ((faithful b a).mp k)⟩
  have step (a b k : Event) (h : Independent a k ∧ Independent b k ∧ Comparable a b) :
      (f a).1 < (f k).1 ↔ (f b).1 < (f k).1 := by
    apply same_side (sep a k h.1) (sep b k h.2.1)
    rcases h.2.2 with ab | ba
    · exact Or.inl ((faithful a b).mpr ab)
    · exact Or.inr ((faithful b a).mpr ba)
  have right (k a b : Event) (h : Independent a k ∧ Independent b k ∧ Comparable a b) :
      (f k).1 < (f a).1 ↔ (f k).1 < (f b).1 := by
    have s := step a b k h
    have na := distinct_first (sep a k h.1)
    have nb := distinct_first (sep b k h.2.1)
    constructor
    · intro left
      exact lt_of_le_of_ne (le_of_not_gt (fun t => (not_lt_of_gt left) (s.mpr t))) (Ne.symm nb)
    · intro left
      exact lt_of_le_of_ne (le_of_not_gt (fun t => (not_lt_of_gt left) (s.mp t))) (Ne.symm na)
  have reverse : (f 0).1 < (f 1).1 ↔ (f 1).1 < (f 0).1 := by
    calc
      _ ↔ (f 2).1 < (f 1).1 := step 0 2 1 (by decide)
      _ ↔ (f 2).1 < (f 3).1 := right 2 1 3 (by decide)
      _ ↔ (f 8).1 < (f 3).1 := step 2 8 3 (by decide)
      _ ↔ (f 8).1 < (f 7).1 := right 8 3 7 (by decide)
      _ ↔ (f 5).1 < (f 7).1 := step 8 5 7 (by decide)
      _ ↔ (f 5).1 < (f 6).1 := right 5 7 6 (by decide)
      _ ↔ (f 5).1 < (f 4).1 := right 5 6 4 (by decide)
      _ ↔ (f 3).1 < (f 4).1 := step 5 3 4 (by decide)
      _ ↔ (f 3).1 < (f 2).1 := right 3 4 2 (by decide)
      _ ↔ (f 1).1 < (f 2).1 := step 3 1 2 (by decide)
      _ ↔ (f 1).1 < (f 0).1 := right 1 2 0 (by decide)
  rcases lt_or_gt_of_ne (distinct_first (sep 0 1 (by decide))) with left | rightwards
  · exact (not_lt_of_gt left) (reverse.mp left)
  · exact (not_lt_of_gt rightwards) (reverse.mpr rightwards)

#print axioms same_side
#print axioms no_faithful_line

end OPH.Receipts.PaidEventLine
