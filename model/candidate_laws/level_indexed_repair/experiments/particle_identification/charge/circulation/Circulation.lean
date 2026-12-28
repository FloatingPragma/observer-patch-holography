import Std

/- A local meter for ordinary three-door service. Receipts and grants do
   not turn a door. Only the numbers of intervening issues enter. -/
namespace RepairCircuit

abbrev Door := Fin 3

def advance (h : Door) : Door := ⟨(h.val + 1) % 3, Nat.mod_lt _ (by decide)⟩

def rank (h d : Door) : Nat := (d.val + 3 - h.val) % 3

def after : Door → Nat → Door
  | h, 0 => h
  | h, n+1 => after (advance h) n

def hit (h d : Door) : Int := if h = d then 1 else 0

def paid : Door → Nat → Door → Int
  | _, 0, _ => 0
  | h, n+1, d => hit h d + paid (advance h) n d

/-- The target is reached after just this many earlier issues. -/
theorem first (h d : Door) :
    after h (rank h d) = d ∧
    (∀ j : Fin 3, j.val < rank h d → after h j.val ≠ d) ∧ rank h d < 3 := by
  revert h d
  decide

def price (s : Nat) (h d : Door) : Nat := 2 + rank h d - s

/-- To pay the target after k earlier issues requires a reserve and k+1
    spendable units. Earlier issues have weaker funding thresholds. -/
theorem enough (s g : Nat) (h d : Door) :
    price s h d ≤ g ↔ 2 + rank h d ≤ s + g := by
  unfold price
  omega

private theorem turn (h d : Door) :
    (rank (advance h) d : Int) - rank h d = 3 * hit h d - 1 := by
  revert h d
  decide

theorem turnover (h d : Door) (n : Nat) :
    (rank (after h n) d : Int) - rank h d = 3 * paid h n d - n := by
  induction n generalizing h with
  | zero => simp [after,paid]
  | succ n ih =>
    rw [after, paid]
    have := ih (advance h)
    have := turn h d
    omega

def gap (s : Nat) (h v w : Door) : Int :=
  (price s h v : Int) - price s h w

/-- Endpoint price differences recover the difference of the two directed
    counts, including intervals with unobserved complete turns. -/
theorem counts (s t n : Nat) (h v w : Door) (hs : s ≤ 2) (ht : t ≤ 2) :
    gap t (after h n) v w - gap s h v w =
      3 * (paid h n v - paid h n w) := by
  have := turnover h v n
  have := turnover h w n
  unfold gap price
  omega

/-- One recorded debit count fixes the common offset left by the gaps. -/
theorem reconstruct (s t n : Nat) (h d : Door) (hs : s ≤ 2) (ht : t ≤ 2) :
    3 * paid h n d =
      (n : Int) + price t (after h n) d - price s h d + t - s := by
  have := turnover h d n
  unfold price
  omega

/-- Each station on an oriented circuit designates its forward and backward
    doors. The proof also permits stations repeated on a walk. -/
structure Stop where
  h : Door
  forward : Door
  backward : Door
  opening : Nat
  closing : Nat
  issues : Nat
  ready : opening ≤ 2
  finalBand : closing ≤ 2

def change (x : Stop) : Int :=
  gap x.closing (after x.h x.issues) x.forward x.backward -
  gap x.opening x.h x.forward x.backward

def flux (x : Stop) : Int :=
  paid x.h x.issues x.forward - paid x.h x.issues x.backward

theorem circulation (walk : List Stop) :
    (walk.map change).sum = 3 * (walk.map flux).sum := by
  induction walk with
  | nil => simp
  | cons x xs ih =>
    have hx : change x = 3 * flux x :=
      counts x.opening x.closing x.issues x.h x.forward x.backward x.ready x.finalBand
    simp only [List.map_cons, List.sum_cons, hx, ih]
    omega

/- Arbitrary finite opening stocks. Measure a repetition that needed a
   positive cumulative grant count. A negative adjusted value is a price
   difference relative to complete turns, never a negative admission. -/
def repeatedPrice (s : Nat) (h d : Door) (k : Nat) : Nat :=
  2 + rank h d + 3 * k - s

def adjusted (s : Nat) (h d : Door) (k : Nat) : Int :=
  (repeatedPrice s h d k : Int) - 3 * k

theorem repeat_door (h d : Door) (k : Nat) :
    after h (rank h d + 3 * k) = d := by
  have cycle (a : Door) : advance (advance (advance a)) = a := by
    revert a
    decide
  induction k with
  | zero => simpa using (first h d).1
  | succ k ih =>
    rw [Nat.mul_succ, ← Nat.add_assoc, after, after, after, cycle]
    exact ih

theorem funded (s : Nat) (h d : Door) (k : Nat)
    (enoughWork : 0 < repeatedPrice s h d k) :
    adjusted s h d k = 2 + (rank h d : Int) - s := by
  unfold adjusted
  unfold repeatedPrice at *
  omega

/-- Credit increments plus direct grants count incoming units.
    This version does not use a measured debit count. -/
theorem incoming (h d : Door) (s t n f k j : Nat)
    (balance : t + n = s + f)
    (before : 0 < repeatedPrice s h d k)
    (later : 0 < repeatedPrice t (after h n) d j) :
    3 * paid h n d =
      (f : Int) + adjusted t (after h n) d j - adjusted s h d k := by
  rw [funded _ _ _ _ later, funded _ _ _ _ before]
  have := turnover h d n
  omega

end RepairCircuit
