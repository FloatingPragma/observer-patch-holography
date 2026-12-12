import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The link starts sharp and is unread. Compare equal final records of
two strict histories at fixed orientation. For a held five-level stock
only equality with the identity word enters the released effect. -/
namespace ReciprocalSeam.Tag

inductive Stock where
  | V | C (n : Fin 3) | U | L | D

open Stock

def bit : Stock → Bool
  | U | D => true
  | _ => false

def weak (i : Bool) := if i then U else L
def opening (p : Bool) := if p then D else V

noncomputable section

def charge (c u l : ℝ) : Stock → ℝ
  | V => 0
  | C _ => c
  | U => u
  | L => l
  | D => u + l

def half (c d : ℝ) := charge c (d / 2) (d / 2)

theorem same_parent (c u l : ℝ) :
    half c (u + l) D = charge c u l D := by
  simp only [half, charge]
  linarith

def shift (q : Stock → ℝ) (x y : Stock) := q y - q x
def write (q : Stock → ℝ) (x y : Stock) :=
  (shift q x y, bit x ^^ bit y)
def join (a b : ℝ × Bool) := (a.1 + b.1, a.2 ^^ b.2)

/-- The peer records the same bit on either orientation of a strict write. -/
theorem reciprocal (p i : Bool) :
    (bit (opening p) ^^ bit (weak i)) =
    (bit (opening (!p)) ^^ bit (weak (!i))) := by
  cases p <;> cases i <;> rfl

/-- A staged stock on the gateway cancels from an exchange and return. -/
theorem telescope (q : Stock → ℝ) (x y z : Stock) :
    join (write q x y) (write q y z) = write q x z := by
  apply Prod.ext
  · simp only [join, write, shift]
    linarith
  · simp only [join, write]
    cases bit x <;> cases bit y <;> cases bit z <;> rfl

def common (q : Stock → ℝ) (p i k : Bool) :=
  shift q (opening p) (weak i) + shift q (weak i) (weak k)
def commonTag (q : Stock → ℝ) (p i k : Bool) :=
  join (write q (opening p) (weak i)) (write q (weak i) (weak k))
def separate (q : Stock → ℝ) (p i k : Bool) :=
  (shift q (opening p) (weak i), shift q (weak i) (weak k))
def separateTag (q : Stock → ℝ) (p i k : Bool) :=
  (write q (opening p) (weak i), write q (weak i) (weak k))

/-- These are exactly the block-preserving transitions on held singles. -/
inductive Held : Stock → Stock → Prop where
  | colour (a b : Fin 3) : Held (C a) (C b)
  | doublet (i k : Bool) : Held (weak i) (weak k)

variable {c u l : ℝ}

private theorem scalar (ne : u ≠ l) (x : Stock) (i j : Bool) :
    shift (charge c u l) x (weak i) = shift (charge c u l) x (weak j) ↔ i = j := by
  cases i <;> cases j <;> simp [shift, weak, charge, ne, Ne.symm ne]

private theorem tagged (q : Stock → ℝ) (x : Stock) (i j : Bool) :
    write q x (weak i) = write q x (weak j) ↔ i = j := by
  refine ⟨fun h => ?_, fun h => by rw [h]⟩
  have t := congrArg Prod.snd h
  simp only [write] at t
  cases i <;> cases j <;> cases bit x <;> simp_all [weak, bit]

theorem shared (ne : u ≠ l) (p i k j m : Bool) :
    (common (charge c u l) p i k = common (charge c u l) p j m ↔ k = m) ∧
    (commonTag (half c (u+l)) p i k = commonTag (half c (u+l)) p j m ↔ k = m) := by
  constructor
  · unfold common
    rw [← scalar (c := c) ne (opening p) k m]
    unfold shift
    constructor <;> intro h <;> linarith
  · unfold commonTag
    rw [telescope, telescope, tagged]

theorem distinct_links (ne : u ≠ l) (p i k j m : Bool) :
    (separate (charge c u l) p i k = separate (charge c u l) p j m ↔ i = j ∧ k = m) ∧
    (separateTag (half c (u+l)) p i k = separateTag (half c (u+l)) p j m ↔
      i = j ∧ k = m) := by
  unfold separate separateTag
  rw [Prod.mk.injEq, Prod.mk.injEq, scalar ne, tagged]
  by_cases h : i = j
  · subst j
    rw [scalar ne, tagged]
    exact ⟨Iff.rfl, Iff.rfl⟩
  · simp [h]

theorem held_zero (ne : u ≠ l) {x y : Stock} (h : Held x y) :
    shift (charge c u l) x y = 0 ↔ write (half c (u+l)) x y = (0, false) := by
  cases h with
  | colour => simp [shift, charge, write, half, bit]
  | doublet i k =>
    cases i <;> cases k <;>
      simp [shift, charge, weak, write, half, bit, sub_eq_zero, ne, Ne.symm ne]

/-- Full held-sector equality fails. Opposite flips coalesce away from zero. -/
theorem held_flips (ne : u ≠ l) :
    shift (charge c u l) U L ≠ shift (charge c u l) L U ∧
    write (half c (u+l)) U L = (0, true) ∧ write (half c (u+l)) L U = (0, true) := by
  simp [shift, charge, write, half, bit]
  intro h
  exact ne (by linarith)

/-- Both ordinary splits meet the unequal-charge hypothesis at one parent. -/
theorem quarters (d : ℝ) (hd : d ≠ 0) :
    (0 : ℝ) ≠ d ∧ d/4 ≠ 3*d/4 ∧ d/4 + 3*d/4 = d := by
  exact ⟨Ne.symm hd, fun h => hd (by linarith), by linarith⟩

/-- Exact coincidence tests used by the three material comparisons. -/
def Agreement (q h : Stock → ℝ) : Prop :=
  (∀ p i k j m, common q p i k = common q p j m ↔ commonTag h p i k = commonTag h p j m) ∧
  (∀ p i k j m, separate q p i k = separate q p j m ↔
    separateTag h p i k = separateTag h p j m) ∧
  ∀ x y, Held x y → (shift q x y = 0 ↔ write h x y = (0, false))

theorem agreement (ne : u ≠ l) : Agreement (charge c u l) (half c (u+l)) := by
  refine ⟨fun p i k j m => ?_, fun p i k j m => ?_, fun _ _ h => held_zero ne h⟩
  · obtain ⟨a, b⟩ := shared (c := c) ne p i k j m
    exact a.trans b.symm
  · obtain ⟨a, b⟩ := distinct_links (c := c) ne p i k j m
    exact a.trans b.symm

theorem control (c d : ℝ) (hd : d ≠ 0) :
    Agreement (charge c 0 d) (half c d) ∧
    Agreement (charge c (d/4) (3*d/4)) (half c d) := by
  obtain ⟨a, b, total⟩ := quarters d hd
  exact ⟨by simpa only [zero_add] using agreement (c := c) a,
         by simpa only [total] using agreement (c := c) b⟩

assert_no_sorry same_parent
assert_no_sorry reciprocal
assert_no_sorry telescope
assert_no_sorry shared
assert_no_sorry distinct_links
assert_no_sorry held_zero
assert_no_sorry held_flips
assert_no_sorry quarters
assert_no_sorry agreement
assert_no_sorry control

end
end ReciprocalSeam.Tag
