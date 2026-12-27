import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Logic.Basic
import Mathlib.Tactic.Abel
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# The books balance: the seams around a region read the charge it has gained

WHAT IS READ.  Cells `C` and seams `S`; every seam joins its left cell and its right cell
(`Seams`).  The books (`Books`) hold a charge on every cell and a reading on every seam, with values
in any additive commutative group `G` (whole numbers, or the thirds of the labelled code).  A repair
across the seam `s` with the amount `δ` writes the equation `eq:write` of the flagship paper
(`Seams.repair`): the reading on the seam rises by `δ`, the left cell gains `δ` and the right cell
loses `δ`.  A history is a finite list of repairs (`Seams.history`).  For a finite set `B` of cells,
the outward reading of a seam counts its reading with the sign `+` when its left cell lies in `B`
and with `-` when its right cell lies in `B` (`Seams.outward`); the seams around `B` are those with
exactly one cell in `B` (`Seams.around`), and `Seams.rim` is the sum of their outward readings.

WHAT IS ASSUMED.  Finitely many seams.  Nothing about the cells, the amounts or the order of the
repairs; a seam may even join a cell to itself, and such a seam changes no charge and is around no
region.

WHAT IS PROVED (Proposition "The books balance", `prop:gauss` of the flagship paper).
* `Seams.outward_eq_zero_of_not_around`, `Seams.rim_eq_sum`: a seam with both cells in `B`, or with
  neither, contributes nothing, so the rim is the sum of the outward readings over all seams.
* `Seams.rim_repair`, `Seams.chargeIn_repair`: one repair changes the rim and the charge in `B` by
  the same amount.
* `Seams.books_balance`: for every set `B` of cells, over every finite history of repairs, the change
  of the sum of the outward readings on the seams around `B` equals the change of the charge in `B`.
* `Seams.charge_from_rim`: two histories from the same books that end with the same readings on the
  seams around `B` end with the same charge in `B`, whatever happened inside.

The readings are counts that the books hold.  No electric calibration, no pair of opposite species
and no response to a probe is assumed or proved.
-/

namespace OPH.SeamBooksBalance

/-- The seams of a screen: every seam joins its left cell and its right cell. -/
structure Seams (C S : Type*) where
  /-- The left cell of a seam: the cell that gains the amount of a repair. -/
  left : S → C
  /-- The right cell of a seam: the cell that loses the amount of a repair. -/
  right : S → C

/-- The books: a charge on every cell and a reading on every seam. -/
@[ext]
structure Books (C S G : Type*) where
  /-- The charge of every cell. -/
  charge : C → G
  /-- The reading on every seam. -/
  reading : S → G

variable {C S G : Type*} [DecidableEq C] [DecidableEq S] [AddCommGroup G]

namespace Seams

variable (σ : Seams C S)

/-- **One repair** across the seam `s` with the amount `δ` (equation `eq:write`): the reading on
the seam rises by `δ`, the left cell gains `δ` and the right cell loses `δ`. -/
def repair (b : Books C S G) (s : S) (δ : G) : Books C S G where
  charge c := b.charge c + (if c = σ.left s then δ else 0) - (if c = σ.right s then δ else 0)
  reading t := if t = s then b.reading t + δ else b.reading t

/-- The charges after one repair. -/
theorem repair_charge (b : Books C S G) (s : S) (δ : G) (c : C) :
    (σ.repair b s δ).charge c
      = b.charge c + (if c = σ.left s then δ else 0) - (if c = σ.right s then δ else 0) := rfl

/-- The readings after one repair. -/
theorem repair_reading (b : Books C S G) (s : S) (δ : G) (t : S) :
    (σ.repair b s δ).reading t = if t = s then b.reading t + δ else b.reading t := rfl

/-- A history of repairs: seams with their amounts, one after another. -/
def history (b : Books C S G) (l : List (S × G)) : Books C S G :=
  l.foldl (fun b p => σ.repair b p.1 p.2) b

/-- The outward reading of the seam `t` for the region `B`: its reading counted with `+` when its
left cell lies in `B` and with `-` when its right cell lies in `B`. -/
def outward (B : Finset C) (E : S → G) (t : S) : G :=
  (if σ.left t ∈ B then E t else 0) - (if σ.right t ∈ B then E t else 0)

/-- The seams around the region `B`: exactly one of their two cells lies in `B`. -/
def around [Fintype S] (B : Finset C) : Finset S :=
  Finset.univ.filter (fun t => Xor' (σ.left t ∈ B) (σ.right t ∈ B))

/-- The sum of the outward readings on the seams around the region `B`. -/
def rim [Fintype S] (B : Finset C) (E : S → G) : G :=
  ∑ t ∈ σ.around B, σ.outward B E t

omit [DecidableEq C] [DecidableEq S] in
/-- The charge in the region `B`. -/
def chargeIn (B : Finset C) (q : C → G) : G := ∑ c ∈ B, q c

omit [DecidableEq S] in
/-- A seam with both cells in the region, or with neither, contributes no outward reading. -/
theorem outward_eq_zero_of_not_around (B : Finset C) (E : S → G) {t : S}
    (ht : ¬ Xor' (σ.left t ∈ B) (σ.right t ∈ B)) : σ.outward B E t = 0 := by
  unfold outward
  by_cases hl : σ.left t ∈ B
  · have hr : σ.right t ∈ B := by
      by_contra hr
      exact ht (Or.inl ⟨hl, hr⟩)
    rw [if_pos hl, if_pos hr, sub_self]
  · have hr : σ.right t ∉ B := by
      intro hr
      exact ht (Or.inr ⟨hr, hl⟩)
    rw [if_neg hl, if_neg hr, sub_self]

omit [DecidableEq S] in
/-- The rim of a region is the sum of the outward readings over all seams. -/
theorem rim_eq_sum [Fintype S] (B : Finset C) (E : S → G) :
    σ.rim B E = ∑ t, σ.outward B E t := by
  unfold rim around
  rw [Finset.sum_filter]
  refine Finset.sum_congr rfl (fun t _ => ?_)
  by_cases ht : Xor' (σ.left t ∈ B) (σ.right t ∈ B)
  · rw [if_pos ht]
  · rw [if_neg ht, σ.outward_eq_zero_of_not_around B E ht]

/-- One repair changes the outward reading of its own seam by `±δ`, and of no other seam. -/
theorem outward_repair (B : Finset C) (b : Books C S G) (s : S) (δ : G) (t : S) :
    σ.outward B (σ.repair b s δ).reading t
      = σ.outward B b.reading t
        + (if t = s then (if σ.left s ∈ B then δ else 0) - (if σ.right s ∈ B then δ else 0)
          else 0) := by
  unfold outward
  simp only [repair_reading]
  by_cases e : t = s
  · subst e
    by_cases hl : σ.left t ∈ B <;> by_cases hr : σ.right t ∈ B <;> simp only [hl, hr, if_true,
      if_false] <;> abel
  · simp only [if_neg e, add_zero]

/-- **One repair, on the rim.**  A repair across `s` with the amount `δ` changes the sum of the outward
readings around `B` by `δ` if the left cell of `s` lies in `B`, less `δ` if its right cell does. -/
theorem rim_repair [Fintype S] (B : Finset C) (b : Books C S G) (s : S) (δ : G) :
    σ.rim B (σ.repair b s δ).reading
      = σ.rim B b.reading
        + ((if σ.left s ∈ B then δ else 0) - (if σ.right s ∈ B then δ else 0)) := by
  rw [σ.rim_eq_sum, σ.rim_eq_sum]
  simp only [σ.outward_repair B b s δ, Finset.sum_add_distrib]
  rw [Finset.sum_ite_eq' Finset.univ s, if_pos (Finset.mem_univ s)]

/-- **One repair, on the charge.**  A repair across `s` with the amount `δ` changes the charge in `B`
by `δ` if the left cell of `s` lies in `B`, less `δ` if its right cell does. -/
theorem chargeIn_repair (B : Finset C) (b : Books C S G) (s : S) (δ : G) :
    chargeIn B (σ.repair b s δ).charge
      = chargeIn B b.charge
        + ((if σ.left s ∈ B then δ else 0) - (if σ.right s ∈ B then δ else 0)) := by
  unfold chargeIn
  simp only [repair_charge, Finset.sum_sub_distrib, Finset.sum_add_distrib]
  rw [Finset.sum_ite_eq' B (σ.left s), Finset.sum_ite_eq' B (σ.right s)]
  abel

/-- **The books balance after one repair.**  The change of the sum of the outward readings around `B`
equals the change of the charge in `B`. -/
theorem books_balance_repair [Fintype S] (B : Finset C) (b : Books C S G) (s : S) (δ : G) :
    σ.rim B (σ.repair b s δ).reading - σ.rim B b.reading
      = chargeIn B (σ.repair b s δ).charge - chargeIn B b.charge := by
  rw [σ.rim_repair, σ.chargeIn_repair]
  abel

/-- **The books balance** (`prop:gauss`).  For every set `B` of cells, the sum of the outward
readings on the seams around `B` changes over any finite history of repairs by exactly the change of
the charge in `B`. -/
theorem books_balance [Fintype S] (B : Finset C) (b : Books C S G) (l : List (S × G)) :
    σ.rim B (σ.history b l).reading - σ.rim B b.reading
      = chargeIn B (σ.history b l).charge - chargeIn B b.charge := by
  induction l generalizing b with
  | nil => simp [history]
  | cons p l ih =>
    have h1 := σ.books_balance_repair B b p.1 p.2
    have h2 := ih (σ.repair b p.1 p.2)
    show σ.rim B (σ.history (σ.repair b p.1 p.2) l).reading - σ.rim B b.reading
      = chargeIn B (σ.history (σ.repair b p.1 p.2) l).charge - chargeIn B b.charge
    rw [← sub_add_sub_cancel _ (σ.rim B (σ.repair b p.1 p.2).reading),
      ← sub_add_sub_cancel (chargeIn B (σ.history (σ.repair b p.1 p.2) l).charge)
        (chargeIn B (σ.repair b p.1 p.2).charge), h1, h2]

/-- **The rim reads the charge.**  Two histories of repairs from the same books that end with the same
readings on the seams around `B` end with the same charge in `B`, whatever happened inside. -/
theorem charge_from_rim [Fintype S] (B : Finset C) (b : Books C S G) (l₁ l₂ : List (S × G))
    (h : ∀ t ∈ σ.around B, (σ.history b l₁).reading t = (σ.history b l₂).reading t) :
    chargeIn B (σ.history b l₁).charge = chargeIn B (σ.history b l₂).charge := by
  have e₁ := σ.books_balance B b l₁
  have e₂ := σ.books_balance B b l₂
  have hr : σ.rim B (σ.history b l₁).reading = σ.rim B (σ.history b l₂).reading := by
    unfold rim
    refine Finset.sum_congr rfl (fun t ht => ?_)
    unfold outward
    rw [h t ht]
  rw [hr] at e₁
  have := e₁.symm.trans e₂
  exact sub_left_injective this

end Seams

end OPH.SeamBooksBalance

assert_no_sorry OPH.SeamBooksBalance.Seams.rim_eq_sum
assert_no_sorry OPH.SeamBooksBalance.Seams.rim_repair
assert_no_sorry OPH.SeamBooksBalance.Seams.chargeIn_repair
assert_no_sorry OPH.SeamBooksBalance.Seams.books_balance_repair
assert_no_sorry OPH.SeamBooksBalance.Seams.books_balance
assert_no_sorry OPH.SeamBooksBalance.Seams.charge_from_rim

#print axioms OPH.SeamBooksBalance.Seams.books_balance_repair
#print axioms OPH.SeamBooksBalance.Seams.books_balance
#print axioms OPH.SeamBooksBalance.Seams.charge_from_rim
