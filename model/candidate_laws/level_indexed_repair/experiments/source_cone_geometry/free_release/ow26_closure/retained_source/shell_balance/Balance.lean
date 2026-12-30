import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A cut includes all its working contacts, including transfers to a terminal outside.
Tickets are distinct occurrences. Its signed *inward* reading is receipts minus issues.
These are dimensionless work counts. -/
namespace ShellBalance

open scoped BigOperators

theorem cut_balance {V E : Type*} [DecidableEq V] (cut : Finset V) (tickets : Finset E)
    (payer payee : E → V) (start grant finish : V → ℤ)
    (books : ∀ v ∈ cut, finish v - start v - grant v = ∑ e ∈ tickets,
      ((if v = payee e then (1:ℤ) else 0) - (if v = payer e then 1 else 0))) :
    (∑ v ∈ cut, finish v) - (∑ v ∈ cut, start v) - (∑ v ∈ cut, grant v) =
    ∑ e ∈ tickets, ((if payee e ∈ cut then (1:ℤ) else 0) -
                    (if payer e ∈ cut then 1 else 0)) := by
  classical
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  calc
    _ = ∑ v ∈ cut, ∑ e ∈ tickets,
       ((if v = payee e then (1:ℤ) else 0) - (if v = payer e then 1 else 0)) :=
      Finset.sum_congr rfl books
    _ = _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro e _
      simp [Finset.sum_sub_distrib]

/-- Inward blank minus inward unknown, with common grants. Partial filling leaves exactly
the final stock difference uncounted. An outward-positive reader reverses the subtraction. -/
theorem blank_minus_unknown (b₀ u₀ b₁ u₁ grant bIn uIn : ℤ)
    (hb : b₁ - b₀ - grant = bIn) (hu : u₁ - u₀ - grant = uIn) :
    bIn - uIn = (u₀ - b₀) - (u₁ - b₁) := by omega

section Firing
variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Element k of home u's outgoing stack gives the payee of its (k+1)th issue.
Use the same stack in both runs, e.g. the same opening door and three-door cycle. -/
def arrivals (door : V → ℕ → V) (n : V → ℕ) (v : V) : ℕ :=
  ∑ u, ((Finset.range (n u)).filter (fun k => door u k = v)).card

theorem arrivals_mono (door : V → ℕ → V) {n m : V → ℕ} (hm : ∀ u, n u ≤ m u) (v : V) :
    arrivals door n v ≤ arrivals door m v := by
  apply Finset.sum_le_sum
  intro u _
  exact Finset.card_le_card (Finset.filter_subset_filter _ (Finset.range_mono (hm u)))

def balance (s : V → ℤ) (door : V → ℕ → V) (n : V → ℕ) (v : V) : ℤ :=
  s v + arrivals door n v - n v

def issue (n : V → ℕ) (v w : V) : ℕ := if w = v then n w + 1 else n w

inductive Legal (s : V → ℤ) (door : V → ℕ → V) : (V → ℕ) → Prop where
  | start : Legal s door (fun _ => 0)
  | pay {n} (past : Legal s door n) (v : V) (canPay : 2 ≤ balance s door n v) :
      Legal s door (issue n v)

/-- First-excess proof against any stabilizing upper schedule. A sink's count remains
zero and its balance can exceed one; only legal tested payers need a stability bound. -/
theorem least_action {s t : V → ℤ} (more : ∀ v, s v ≤ t v)
    {door : V → ℕ → V} {n : V → ℕ} (run : Legal s door n) (m : V → ℕ)
    (stable : ∀ v, 0 < n v → balance t door m v ≤ 1) :
    ∀ v, n v ≤ m v := by
  induction run with
  | start => simp
  | @pay n past v legal ih =>
    have old : ∀ w, n w ≤ m w := by
      apply ih
      intro w hw
      apply stable w
      by_cases h : w = v
      · simp [issue, h]
      · simpa [issue, h] using hw
    intro w
    by_cases hw : w = v
    · subst w
      have hs := stable v (by simp [issue])
      have ha := arrivals_mono door old v
      have h := more v
      have hn := old v
      rw [show issue n v v = n v + 1 by simp [issue]]
      unfold balance at hs legal
      omega
    · simpa [issue, hw] using old w

/-- Record the cumulative outside funding separately from the firings. Each
grant adds nonnegative stock. A collector may receive and never fire. -/
inductive Staged (base : V → ℤ) (door : V → ℕ → V) : (V → ℤ) → (V → ℕ) → Prop where
  | start : Staged base door (fun _ => 0) (fun _ => 0)
  | addGrant {g n} (past : Staged base door g n) (extra : V → ℤ)
      (positive : ∀ v, 0 ≤ extra v) : Staged base door (fun v => g v + extra v) n
  | pay {g n} (past : Staged base door g n) (v : V)
      (ready : 2 ≤ balance (fun w => base w + g w) door n v) :
      Staged base door g (issue n v)

/-- Putting the common budget aside at the start preserves the legality of
each payment in any of the staged histories that used at most that budget. -/
theorem funded_legal {base : V → ℤ} {door : V → ℕ → V} {g n}
    (run : Staged base door g n) (total : V → ℤ) (within : ∀ v, g v ≤ total v) :
    Legal (fun v => base v + total v) door n := by
  induction run with
  | start => exact .start
  | addGrant past extra positive ih =>
    apply ih
    intro v
    have h := within v
    have p := positive v
    dsimp at h
    omega
  | pay past v ready ih =>
    apply Legal.pay (ih within)
    unfold balance at ready ⊢
    have h := within v
    dsimp at *
    omega

/-- A source grant can be paid before or after the common exposure. On
clearance the counts at every payer coincide. The order and contents of
individual notebook entries remain free to differ. -/
theorem same_budget_counts {base budget : V → ℤ} {door : V → ℕ → V} {n m}
    (early : Staged base door budget n) (late : Staged base door budget m)
    (stableLate : ∀ v, 0 < n v → balance (fun w => base w + budget w) door m v ≤ 1)
    (stableEarly : ∀ v, 0 < m v → balance (fun w => base w + budget w) door n v ≤ 1) :
    n = m := by
  have en := funded_legal early budget (fun _ => le_rfl)
  have lm := funded_legal late budget (fun _ => le_rfl)
  funext v
  exact le_antisymm (least_action (fun _ => le_rfl) en m stableLate v)
    (least_action (fun _ => le_rfl) lm n stableEarly v)

assert_no_sorry funded_legal
assert_no_sorry same_budget_counts

/-- Count first fills of selected working homes and numbered terminal issues. -/
def terminalTally (base budget : V → ℤ) (door : V → ℕ → V)
    (n : V → ℕ) (homes : Finset V) (outlet : V → ℕ → Bool) : ℤ :=
  (∑ v ∈ homes, (balance (fun w => base w + budget w) door n v - base v)) +
  ∑ u, (((Finset.range (n u)).filter (fun k => outlet u k = true)).card : ℤ)

/-- Each source grant has one measured terminal record. -/
def sourceHits {q : ℕ} (selected : Fin q → Bool) : ℤ :=
  ((Finset.univ.filter (fun i => selected i = true)).card : ℤ)

/-- Subtract the source's own bins from the total in each funding order. -/
theorem terminal_probe_contrast {base budget : V → ℤ} {door : V → ℕ → V} {n m}
    (early : Staged base door budget n) (late : Staged base door budget m)
    (stableLate : ∀ v, 0 < n v → balance (fun w => base w + budget w) door m v ≤ 1)
    (stableEarly : ∀ v, 0 < m v → balance (fun w => base w + budget w) door n v ≤ 1)
    (homes : Finset V) (outlet : V → ℕ → Bool) {q : ℕ}
    (before after : Fin q → Bool) :
    let delta := (terminalTally base budget door n homes outlet - sourceHits before) -
                 (terminalTally base budget door m homes outlet - sourceHits after)
    delta = sourceHits after - sourceHits before ∧ |delta| ≤ (q : ℤ) := by
  obtain rfl := same_budget_counts early late stableLate stableEarly
  dsimp only
  have count (f : Fin q → Bool) : 0 ≤ sourceHits f ∧ sourceHits f ≤ (q : ℤ) := by
    have h := Finset.card_le_card (Finset.filter_subset (fun i => f i = true) Finset.univ)
    simp only [Finset.card_univ, Fintype.card_fin] at h
    unfold sourceHits
    omega
  obtain ⟨_, _⟩ := count before
  obtain ⟨_, _⟩ := count after
  rw [abs_le]
  omega

assert_no_sorry terminal_probe_contrast

/-- Every home that has issued at least once retains at least one unit. -/
theorem retained {s : V → ℤ} {door : V → ℕ → V} {n : V → ℕ} (run : Legal s door n) :
    ∀ w, 0 < n w → 1 ≤ balance s door n w := by
  induction run with
  | start => simp
  | @pay n past v legal ih =>
    intro w positive
    have hm : ∀ a, n a ≤ issue n v a := by intro a; by_cases h : a = v <;> simp [issue, h]
    have ha := arrivals_mono door hm w
    by_cases hw : w = v
    · subst w
      unfold balance at legal ⊢
      have he : issue n v v = n v + 1 := by simp [issue]
      rw [he]
      omega
    · have he : issue n v w = n w := by simp [issue, hw]
      rw [he] at positive
      have h := ih w positive
      unfold balance at h ⊢
      rw [he]
      omega

/-- Funding a working home to at least one suffices to preserve one in every later
legal prefix. This covers the places in the cut already filled when the test opens. -/
theorem opening_persists {s : V → ℤ} {door : V → ℕ → V} {n : V → ℕ}
    (run : Legal s door n) (w : V) (openFull : 1 ≤ s w) : 1 ≤ balance s door n w := by
  by_cases fired : 0 < n w
  · exact retained run w fired
  · unfold balance
    omega

/-- Vacancies anywhere are allowed. A filled site of a stable less-loaded run stays
filled in the fuller run. Both schedules refer to the same stack and common funding. -/
theorem saturated {s t : V → ℤ} (more : ∀ v, s v ≤ t v)
    {door : V → ℕ → V} {n m : V → ℕ} (small : Legal s door n) (large : Legal t door m)
    (stable : ∀ v, 0 < n v → balance t door m v ≤ 1) (w : V)
    (filled : balance s door n w = 1) (finalBound : balance t door m w ≤ 1) :
    balance t door m w = 1 := by
  have le := least_action more small m stable
  by_cases h : 0 < m w
  · have := retained large w h
    omega
  · have hw := le w
    have ha := arrivals_mono door le w
    have hs := more w
    unfold balance at filled finalBound ⊢
    omega

/-! Under staged nonnegative admissions one may count all common grants in the opening
budget when checking a legal sequence. At every actual issue this changes its available
stock by precisely the as-yet-unadmitted grants at that payer, a nonnegative amount.
Use ordinary complete settlement for the upper schedule's endpoint bound. Matching
opening directions is necessary for the two runs to share the outgoing stack.

For a single-surplus probe from a stable opening, follow its reference paid route.
Before the first hit on a differing vacancy, both openings use the same next door at each
payer: their previous issue counts on the paid prefix agree. A hit on such a vacancy
ends that clearance immediately, since one grant alone cannot issue. This argument also
applies across any earlier enrolled pulses whose full routes avoided the uncertain sites.
If the fully occupied reference terminates outside the tested cut and hits a set H of
uncertain interior sites, signed inward flux is zero exactly when all visited sites of H
were occupied; otherwise it is one. Initially vacant sites elsewhere are allowed, but
the reference's actual terminal location must be checked. No physical distance or
gravitational coupling enters these statements. -/

end Firing
end ShellBalance
