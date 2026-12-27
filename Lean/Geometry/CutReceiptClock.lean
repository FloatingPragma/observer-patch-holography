import Mathlib.Tactic

/-!
# A clock read from the signed receipts of one cut

**What is read.** An observer holds a region of homes, given by the membership test `C`. Every
crossing of the boundary of that region leaves one signed receipt on the observer's book:
`true` for a crossing inward, `false` for a crossing outward. The observer reads the one
flattened list of receipts in the order of its book. A `Meter` holds the running balance and
the highest balance reached, and a tick is a receipt at which the highest balance rises.

**What is assumed.** The book holds every crossing of the boundary in its causal order. The
visited homes and the division into releases are witnesses of the proofs. The meter reads
neither of them, and it uses no reset, no label of a unit and no shared oscillator.

**What follows.** Along any walk the balance changes by the membership of the last home minus
the membership of the first (`walk_prefix`, `net_change`). A region inside a larger region ticks
no earlier than the larger one on one prefix (`nested_prefix`). The number of ticks is the rise
of the highest balance (`number_of_ticks`). Releases that each start outside and end inside
give one tick each (`serial_ticks`), two observers whose regions each exclude every source and
include every capture count the same ticks (`compare_cuts`), and a stream whose balance stays
at most `N` and ends at `N` has `N` ticks (`overlapping_end`). The reading is a count of receipts
on one observer's book. It is no elapsed time without a calibration of that observer's clock.
-/

set_option autoImplicit false

namespace OPH.CutReceiptClock

/-- The state of the reader: the running balance of signed receipts and the highest balance
reached. -/
structure Meter where
  balance : ℤ
  high : ℤ
  deriving DecidableEq, Repr

/-- The integer value of a membership test: one for `true`, zero for `false`. -/
def bit (b : Bool) : ℤ := if b then 1 else 0

/-- The meter of a unit that started at offset `n`, given whether it is inside and whether it
has been inside before. -/
def snapshot (n : ℤ) (inside visited : Bool) : Meter :=
  ⟨n + bit inside, n + bit visited⟩

/-- One receipt moves the balance by one, up for an inward crossing and down for an outward
crossing, and the highest balance follows. -/
def advance (m : Meter) (inward : Bool) : Meter :=
  let next := m.balance + (if inward then 1 else -1)
  ⟨next, max m.high next⟩

/-- The meter after a list of receipts read in order. -/
def read (m : Meter) (events : List Bool) : Meter := events.foldl advance m

/-- Reading two lists in a row equals reading the second list from the meter left by the
first. -/
@[simp] theorem read_append (m : Meter) (l r : List Bool) :
    read m (l ++ r) = read (read m l) r := List.foldl_append

/-- The receipt of one step between two homes: inward, outward, or none when both homes lie on
one side of the boundary. -/
def cross : Bool → Bool → List Bool
  | false, true => [true]
  | true, false => [false]
  | _, _ => []

/-- The receipts of a walk that starts at the home `h` and visits the listed homes. A step
between two homes on one side of the boundary leaves no receipt. -/
def cutBook {V : Type*} (inside : V → Bool) : V → List V → List Bool
  | _, [] => []
  | h, j :: tail => cross (inside h) (inside j) ++ cutBook inside j tail

/-- The last home of a walk that starts at `h`. -/
def lastAt {V : Type*} : V → List V → V
  | h, [] => h
  | _, j :: tail => lastAt j tail

/-- One step of a walk updates the snapshot: the membership becomes that of the new home, and
the visited flag is raised when the new home lies inside. -/
theorem crossing_update (n : ℤ) (a b seen : Bool) (old : a = true → seen = true) :
    read (snapshot n a seen) (cross a b) = snapshot n b (seen || b) := by
  cases a <;> cases b <;> cases seen <;>
    simp_all [read, snapshot, advance, cross, bit]

/-- Along every walk the meter equals the snapshot of the last home: the balance records the
membership of the last home, and the highest balance records whether the region was entered. -/
theorem walk_prefix {V : Type*} (C : V → Bool) (n : ℤ) (h : V) (xs : List V)
    (seen : Bool) (old : C h = true → seen = true) :
    read (snapshot n (C h) seen) (cutBook C h xs) =
      snapshot n (C (lastAt h xs)) (seen || xs.any C) := by
  induction xs generalizing h seen with
  | nil => simp [cutBook, read, lastAt]
  | cons j xs ih =>
    rw [cutBook, read_append, crossing_update n (C h) (C j) seen old]
    rw [ih j (seen || C j) (by simp +contextual)]
    simp [lastAt, Bool.or_assoc]

/-- From a zero meter the balance after a walk is the membership of the last home minus the
membership of the first home. -/
theorem net_change {V : Type*} (C : V → Bool) (h : V) (xs : List V) :
    (read ⟨0,0⟩ (cutBook C h xs)).balance = bit (C (lastAt h xs)) - bit (C h) := by
  have t := congrArg Meter.balance
    (walk_prefix C (-bit (C h)) h xs (C h) (fun proof => proof))
  simpa [snapshot, sub_eq_add_neg, add_comm] using t

/-- For a region inside a larger region and a walk that starts outside the larger one, the
highest balance of the smaller region is at most that of the larger region on every walk. -/
theorem nested_prefix {V : Type*} (small large : V → Bool)
    (subset : ∀ x, small x = true → large x = true) (h : V) (xs : List V)
    (out : large h = false) (n : ℤ) :
    (read ⟨n,n⟩ (cutBook small h xs)).high ≤ (read ⟨n,n⟩ (cutBook large h xs)).high := by
  have outSmall : small h = false := by
    cases hs : small h with
    | false => rfl
    | true => simpa [out] using subset h hs
  have left := congrArg Meter.high (walk_prefix small n h xs false (by simp [outSmall]))
  have right := congrArg Meter.high (walk_prefix large n h xs false (by simp [out]))
  simp [snapshot, outSmall, bit] at left
  simp [snapshot, out, bit] at right
  rw [left, right]
  by_cases hs : ∃ x ∈ xs, small x = true
  · have hl : ∃ x ∈ xs, large x = true := by
      obtain ⟨x,hx,seen⟩ := hs
      exact ⟨x,hx,subset x seen⟩
    simp [hs,hl]
  · by_cases hl : ∃ x ∈ xs, large x = true <;> simp [hs,hl]

/-- A meter whose balance is at most its highest balance keeps this order after every list of
receipts. -/
theorem well_formed_after (m : Meter) (events : List Bool) (hm : m.balance ≤ m.high) :
    (read m events).balance ≤ (read m events).high := by
  induction events generalizing m with
  | nil => exact hm
  | cons b bs ih => exact ih (advance m b) (le_max_right _ _)

/-- The number of ticks: the receipts at which the highest balance rises. -/
def rising : Meter → List Bool → ℕ
  | _, [] => 0
  | m, b :: bs =>
    (if m.high < (advance m b).high then 1 else 0) + rising (advance m b) bs

/-- The number of ticks of a list of receipts equals the rise of the highest balance, for
every meter whose balance is at most its highest balance. -/
theorem number_of_ticks (m : Meter) (bs : List Bool) (hm : m.balance ≤ m.high) :
    (rising m bs : ℤ) = (read m bs).high - m.high := by
  induction bs generalizing m with
  | nil => simp [rising, read]
  | cons b bs ih =>
    have hc : (advance m b).balance ≤ (advance m b).high := le_max_right _ _
    have core := ih (advance m b) hc
    have step : (advance m b).high = m.high ∨ (advance m b).high = m.high + 1 := by
      cases b <;> simp [advance, max_def] <;> split <;> omega
    change ((if m.high < (advance m b).high then 1 else 0 : ℕ) +
      rising (advance m b) bs : ℤ) = (read (advance m b) bs).high - m.high
    push_cast
    rcases step with h | h <;> simp [h] at * <;> omega

/-- One release: the home of its source and the homes that the unit visits afterwards. -/
structure Release (V : Type*) where
  source : V
  subsequent : List V

/-- The receipts that a release leaves on the book of the region `C`. -/
def receipts {V : Type*} (C : V → Bool) (w : Release V) :=
  cutBook C w.source w.subsequent

/-- A release serves the region `C` when its source lies outside and its last home lies
inside. -/
def serves {V : Type*} (C : V → Bool) (w : Release V) : Prop :=
  C w.source = false ∧ C (lastAt w.source w.subsequent) = true

/-- A release that serves the region raises a level meter by exactly one in balance and in
highest balance. -/
theorem one_completed {V : Type*} (C : V → Bool) (w : Release V) (ok : serves C w) (n : ℤ) :
    read ⟨n,n⟩ (receipts C w) = ⟨n+1,n+1⟩ := by
  obtain ⟨source, sink⟩ := ok
  have h := walk_prefix C n w.source w.subsequent false (by simp [source])
  have wf := well_formed_after (⟨n,n⟩ : Meter) (receipts C w) (le_refl _)
  unfold receipts at wf ⊢
  cases hit : w.subsequent.any C <;>
    simp [source, sink, hit, snapshot, bit] at h <;>
    rw [h] at wf <;> first | exact h | change n+1 ≤ n at wf; omega

/-- The book of several releases read one after another, with no separator between them. -/
def serialBook {V : Type*} (C : V → Bool) (jobs : List (Release V)) : List Bool :=
  jobs.flatMap (receipts C)

/-- After a list of releases that each serve the region, a level meter stands higher by the
number of releases, in balance and in highest balance. -/
theorem serial_end {V : Type*} (C : V → Bool) (jobs : List (Release V))
    (ok : ∀ w ∈ jobs, serves C w) (n : ℤ) :
    read ⟨n,n⟩ (serialBook C jobs) = ⟨n + jobs.length,n + jobs.length⟩ := by
  induction jobs generalizing n with
  | nil => simp [serialBook, read]
  | cons w ws ih =>
    change read ⟨n,n⟩ (receipts C w ++ serialBook C ws) = _
    rw [read_append, one_completed C w (ok w (by simp)) n,
      ih (fun v hv => ok v (by simp [hv])) (n+1)]
    simp [add_assoc, add_comm]

/-- A list of releases that each serve the region gives exactly one tick per release. -/
theorem serial_ticks {V : Type*} (C : V → Bool) (jobs : List (Release V))
    (ok : ∀ w ∈ jobs, serves C w) (n : ℤ) :
    rising ⟨n,n⟩ (serialBook C jobs) = jobs.length := by
  have h := number_of_ticks (⟨n,n⟩ : Meter) (serialBook C jobs) (le_refl _)
  rw [serial_end C jobs ok n] at h
  simpa using h

/-- Two regions that are each served by every release of one list count the same number of
ticks, for any two starting offsets. The two books need not hold the same crossings. -/
theorem compare_cuts {V : Type*} (C D : V → Bool) (jobs : List (Release V))
    (c : ∀ w ∈ jobs, serves C w) (d : ∀ w ∈ jobs, serves D w) (a b : ℤ) :
    rising ⟨a,a⟩ (serialBook C jobs) = rising ⟨b,b⟩ (serialBook D jobs) := by
  rw [serial_ticks C jobs c a, serial_ticks D jobs d b]

/-- If the balance is at most `K` after every prefix of the receipts and the meter starts with
highest balance at most `K`, then the highest balance is at most `K` at the end. -/
theorem high_bound (m : Meter) (events : List Bool) (K : ℤ) (h : m.high ≤ K)
    (stock : ∀ p s, events = p ++ s → (read m p).balance ≤ K) :
    (read m events).high ≤ K := by
  induction events generalizing m with
  | nil => exact h
  | cons b bs ih =>
    have first := stock [b] bs rfl
    apply ih (advance m b) (max_le h first)
    intro p s hs
    exact stock (b::p) s (by simp [hs])

/-- A stream of receipts whose balance is at most `N` after every prefix and equals `N` at the
end has exactly `N` ticks, also when releases overlap. -/
theorem overlapping_end (events : List Bool) (N : ℕ)
    (stock : ∀ p s, events = p ++ s → (read ⟨0,0⟩ p).balance ≤ N)
    (finalStock : (read ⟨0,0⟩ events).balance = N) :
    rising ⟨0,0⟩ events = N := by
  have lower := well_formed_after (⟨0,0⟩ : Meter) events (le_refl _)
  have upper := high_bound (⟨0,0⟩ : Meter) events N (by simp) stock
  have hits := number_of_ticks (⟨0,0⟩ : Meter) events (le_refl _)
  simp only [Int.sub_zero] at hits
  omega

#print axioms walk_prefix
#print axioms net_change
#print axioms nested_prefix
#print axioms number_of_ticks
#print axioms serial_ticks
#print axioms compare_cuts
#print axioms overlapping_end

end OPH.CutReceiptClock
