import Geometry.ReciprocalSeamUnitResponse

/-! On the sharp primary cut, a strict contact consumes a vacancy and a
double. Compare two source preparations on the same list of booked contacts.
The observables here are the sharp home load and the strict decision at
each contact. The terminal reference acquisition is a separate instrument. -/

namespace OPH.ReciprocalSeam.FreeProbe

inductive Stock where
  | vacancy | single | double
  deriving DecidableEq, Repr

open Stock

def opposite : Stock → Stock → Bool
  | vacancy, double | double, vacancy => true
  | _, _ => false

variable {α : Type} [DecidableEq α]

abbrev Edge (α : Type) := α × α

def touches (e : Edge α) (p : α) : Bool := decide (p = e.1 ∨ p = e.2)

def strict (x : α → Stock) (e : Edge α) : Bool := opposite (x e.1) (x e.2)

def repair (x : α → Stock) (e : Edge α) (p : α) : Stock :=
  if strict x e && touches e p then single else x p

/-- Every booking contributes its own strict or quiet decision. -/
def primary (x : α → Stock) : List (Edge α) → List (Edge α × Bool)
  | [] => []
  | e :: tail => (e, strict x e) :: primary (repair x e) tail

def restored (initial : α → Stock) (claimed : α → Bool) (p : α) : Stock :=
  if claimed p then single else initial p

def available (initial : α → Stock) (claimed : α → Bool) (e : Edge α) : Bool :=
  strict initial e && !claimed e.1 && !claimed e.2

def mark (claimed : α → Bool) (e : Edge α) (accept : Bool) (p : α) : Bool :=
  claimed p || (accept && touches e p)

/-- Greedy matching on the initially opposite stock pairs, in service order. -/
def matching (initial : α → Stock) (claimed : α → Bool) :
    List (Edge α) → List (Edge α × Bool)
  | [] => []
  | e :: tail =>
    let accept := available initial claimed e
    (e, accept) :: matching initial (mark claimed e accept) tail

omit [DecidableEq α] in
private theorem restored_strict (initial : α → Stock) (claimed : α → Bool) (e : Edge α) :
    strict (restored initial claimed) e = available initial claimed e := by
  cases h₁ : claimed e.1 <;> cases h₂ : claimed e.2 <;>
    simp [strict, restored, available, h₁, h₂, opposite]

private theorem restored_repair (initial : α → Stock) (claimed : α → Bool) (e : Edge α) :
    repair (restored initial claimed) e = restored initial (mark claimed e (available initial claimed e)) := by
  funext p
  simp only [repair, restored_strict, restored, mark]
  by_cases hit : (available initial claimed e && touches e p) = true
  · simp [hit]
  · simp [Bool.eq_false_iff.mpr hit]

/-- The two procedures emit identical decisions on every finite schedule. -/
theorem primary_eq_matching (schedule : List (Edge α)) (initial : α → Stock) :
    primary initial schedule = matching initial (fun _ => false) schedule := by
  have general (s : List (Edge α)) (c : α → Bool) :
      primary (restored initial c) s = matching initial c s := by
    induction s generalizing c with
    | nil => rfl
    | cons e t ih => simp only [primary, matching, restored_strict, restored_repair, ih]
  exact general schedule (fun _ => false)

omit [DecidableEq α] in
private theorem equal_available {inside : α → Prop} {x y : α → Stock} {u v : α → Bool}
    (hx : ∀ i, inside i → x i = y i) (hu : ∀ i, inside i → u i = v i)
    {e : Edge α} (incident : inside e.1 ∨ inside e.2)
    (cut : strict x e = true ∨ strict y e = true → (inside e.1 ↔ inside e.2)) :
    available x u e = available y v e := by
  by_cases eligible : strict x e = true ∨ strict y e = true
  · have both : inside e.1 ∧ inside e.2 := by
      rcases incident with h | h
      · exact ⟨h, (cut eligible).mp h⟩
      · exact ⟨(cut eligible).mpr h, h⟩
    simp [available, strict, hx _ both.1, hx _ both.2, hu _ both.1, hu _ both.2]
  · have hx' : strict x e = false := Bool.eq_false_iff.mpr (fun h => eligible (Or.inl h))
    have hy' : strict y e = false := Bool.eq_false_iff.mpr (fun h => eligible (Or.inr h))
    simp [available, hx', hy']

/-- A cut with no initially eligible crossing in either arm shields even the
strict flags on incident boundary services. Neighbor preload words have a
different reader. -/
theorem screened (schedule : List (Edge α)) (inside : α → Prop) [DecidablePred inside]
    (x y : α → Stock) (same : ∀ i, inside i → x i = y i)
    (cut : ∀ e ∈ schedule, strict x e = true ∨ strict y e = true → (inside e.1 ↔ inside e.2)) :
    (primary x schedule).filter (fun r => decide (inside r.1.1 ∨ inside r.1.2)) =
    (primary y schedule).filter (fun r => decide (inside r.1.1 ∨ inside r.1.2)) := by
  rw [primary_eq_matching, primary_eq_matching]
  suffices general : ∀ u v : α → Bool, (∀ i, inside i → u i = v i) →
      (matching x u schedule).filter (fun r => decide (inside r.1.1 ∨ inside r.1.2)) =
      (matching y v schedule).filter (fun r => decide (inside r.1.1 ∨ inside r.1.2)) by
    exact general _ _ (by simp)
  induction schedule with
  | nil => simp [matching]
  | cons e tail ih =>
    intro u v eqc
    have nextCut := fun f h => cut f (List.mem_cons_of_mem e h)
    by_cases h : inside e.1 ∨ inside e.2
    · have eqA := equal_available same eqc h (cut e (by simp))
      have eqN (i) (hi : inside i) :
          mark u e (available x u e) i = mark v e (available y v e) i := by
        simp only [mark, eqA, eqc i hi]
      simpa [matching, h, eqA] using congrArg (List.cons (e, available y v e)) (ih nextCut _ _ eqN)
    · have eqN (i) (hi : inside i) :
          mark u e (available x u e) i = mark v e (available y v e) i := by
        have separate : ¬ (i = e.1 ∨ i = e.2) := by
          rintro (rfl | rfl) <;> simp_all
        simp [mark, touches, separate, eqc i hi]
      simpa [matching, h] using ih nextCut _ _ eqN

/-- List only the services whose strict decisions differ, retaining order. -/
def changes (x y : α → Stock) : List (Edge α) → List (Edge α)
  | [] => []
  | e :: tail =>
    let next := changes (repair x e) (repair y e) tail
    if strict x e = strict y e then next else e :: next

/-- Each changed contact must meet the region reached by earlier changes. -/
def growsFrom (reached : α → Prop) : List (Edge α) → Prop
  | [] => True
  | e :: tail => (reached e.1 ∨ reached e.2) ∧
      growsFrom (fun p => reached p ∨ p = e.1 ∨ p = e.2) tail

theorem changes_grow (schedule : List (Edge α)) (x y : α → Stock) (reached : α → Prop)
    (outside : ∀ p, ¬ reached p → x p = y p) :
    growsFrom reached (changes x y schedule) := by
  classical
  induction schedule generalizing x y reached with
  | nil => trivial
  | cons e tail ih =>
    by_cases eqs : strict x e = strict y e
    · simp only [changes, if_pos eqs]
      apply ih
      intro p hp
      simp [repair, eqs, outside p hp]
    · simp only [changes, if_neg eqs, growsFrom]
      constructor
      · apply Classical.byContradiction
        intro h
        apply eqs
        simp [strict, outside e.1 (fun h₁ => h (Or.inl h₁)), outside e.2 (fun h₂ => h (Or.inr h₂))]
      · apply ih
        intro p hp
        have h₀ : ¬ reached p := fun h => hp (Or.inl h)
        have h₁ : ¬ (p = e.1 ∨ p = e.2) := fun h => hp (Or.inr h)
        simp [repair, touches, h₁, outside p h₀]

def capacity : Stock → Nat
  | single => 0
  | _ => 1

def degree (p : α) : List (Edge α) → Nat
  | [] => 0
  | e :: tail => (touches e p).toNat + degree p tail

def settle (x : α → Stock) : List (Edge α) → α → Stock
  | [] => x
  | e :: tail => settle (repair x e) tail

private theorem used_once (x : α → Stock) (e : Edge α) (p : α) :
    capacity (repair x e p) + (strict x e && touches e p).toNat = capacity (x p) := by
  by_cases hit : (strict x e && touches e p) = true
  · have both := Bool.and_eq_true_iff.mp hit
    have hp : p = e.1 ∨ p = e.2 := of_decide_eq_true both.2
    rcases hp with rfl | rfl <;> cases hl : x e.1 <;> cases hr : x e.2 <;>
      simp_all [repair, strict, opposite, capacity, touches]
  · have miss := Bool.eq_false_iff.mpr hit
    simp [repair, miss]

/-- A home can be the endpoint of at most one strict service in each arm.
The sharper bound charges one incident changed decision per available arm. -/
theorem change_budget (schedule : List (Edge α)) (x y : α → Stock) (p : α) :
    degree p (changes x y schedule) + capacity (settle x schedule p) +
    capacity (settle y schedule p) ≤ capacity (x p) + capacity (y p) := by
  induction schedule generalizing x y with
  | nil => simp [degree, changes, settle]
  | cons e tail ih =>
    have bound := ih (repair x e) (repair y e)
    have ux := used_once x e p
    have uy := used_once y e p
    cases hx : strict x e <;> cases hy : strict y e <;> cases ht : touches e p <;>
      simp [changes, degree, settle, hx, hy, ht] at ux uy ⊢ <;> omega

theorem change_degree (schedule : List (Edge α)) (x y : α → Stock) (p : α) :
    degree p (changes x y schedule) ≤ capacity (x p) + capacity (y p) := by
  have := change_budget schedule x y p
  omega

/-- The native sharp occupation word. -/
def stockLoad : Stock → Nat
  | vacancy => 0
  | single => 1
  | double => 2

def asLoad : Stock → OPH.ReciprocalSeam.Load
  | vacancy => 0
  | single => 1
  | double => 2

/-- The strict flag instrumentation implements the earlier two-stock repair
on all nine sharp inputs. -/
theorem booked_pair (a b : Stock) :
    OPH.ReciprocalSeam.repair (asLoad a) (asLoad b) =
    (asLoad (if opposite a b then single else a), asLoad (if opposite a b then single else b)) := by
  cases a <;> cases b <;> decide

/-- Erasing the strict flags gives the common-list sweep of the unit-response
module, on its domain of distinct contact endpoints. -/
theorem settle_eq_sweep (bookings : List (OPH.ReciprocalSeam.Contact α)) (x : α → Stock) :
    (fun p => asLoad (settle x (bookings.map Subtype.val) p)) =
    OPH.ReciprocalSeam.sweep bookings (fun p => asLoad (x p)) := by
  induction bookings generalizing x with
  | nil => rfl
  | cons e tail ih =>
    have same : (fun p => asLoad (repair x e.val p)) =
        OPH.ReciprocalSeam.service e.val.1 e.val.2 (fun p => asLoad (x p)) := by
      funext p
      let pair := OPH.ReciprocalSeam.repair (asLoad (x e.val.1)) (asLoad (x e.val.2))
      change asLoad (repair x e.val p) =
        (if p = e.val.1 then pair.1 else if p = e.val.2 then pair.2 else asLoad (x p))
      dsimp only [pair]
      rw [booked_pair]
      by_cases hl : p = e.val.1
      · subst p
        by_cases hit : opposite (x e.val.1) (x e.val.2) = true <;>
          simp [repair, strict, touches, hit]
      · by_cases hr : p = e.val.2
        · subst p
          by_cases hit : opposite (x e.val.1) (x e.val.2) = true <;>
            simp [repair, strict, touches, hl, hit]
        · simp [repair, touches, hl, hr]
    exact (ih (repair x e.val)).trans (congrArg (OPH.ReciprocalSeam.sweep tail) same)

private def nextEnd (a b : Stock) : Stock := if opposite a b then single else a

private theorem end_order (a b c d : Stock) :
    stockLoad a ≤ stockLoad c → stockLoad b ≤ stockLoad d →
    stockLoad (nextEnd a b) ≤ stockLoad (nextEnd c d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

private theorem symmetric (a b : Stock) : opposite a b = opposite b a := by
  cases a <;> cases b <;> rfl

private theorem repair_order (x y : α → Stock)
    (h : ∀ p, stockLoad (x p) ≤ stockLoad (y p)) (e : Edge α) (p : α) :
    stockLoad (repair x e p) ≤ stockLoad (repair y e p) := by
  by_cases left : p = e.1
  · subst p
    simpa [nextEnd, repair, strict, touches] using
      end_order _ _ _ _ (h e.1) (h e.2)
  · by_cases right : p = e.2
    · subst p
      simpa [nextEnd, repair, strict, touches, symmetric (x e.2), symmetric (y e.2)] using
        end_order _ _ _ _ (h e.2) (h e.1)
    · simpa [repair, touches, left, right] using h p

/-- Raising stocks with a common service list preserves the coordinatewise
order at every prefix, each itself a finite service list. -/
theorem settle_order (schedule : List (Edge α)) (x y : α → Stock)
    (h : ∀ p, stockLoad (x p) ≤ stockLoad (y p)) (p : α) :
    stockLoad (settle x schedule p) ≤ stockLoad (settle y schedule p) := by
  induction schedule generalizing x y with
  | nil => exact h p
  | cons e tail ih => exact ih _ _ (repair_order x y h e)

/-- A separately prepared double that remains intact with the low source
also remains intact with the high source. A vacancy that remains empty with
the high source also remains empty with the low source. -/
theorem probe_orientation (schedule : List (Edge α)) (x y : α → Stock)
    (h : ∀ p, stockLoad (x p) ≤ stockLoad (y p)) (p : α) :
    (settle x schedule p = double → settle y schedule p = double) ∧
    (settle y schedule p = vacancy → settle x schedule p = vacancy) := by
  have ho := settle_order schedule x y h p
  cases hx : settle x schedule p <;> cases hy : settle y schedule p <;>
    simp_all [stockLoad]

/-- Sum a signed count over an explicitly enumerated survey of homes. -/
def census (f : α → Int) : List α → Int
  | [] => 0
  | p :: tail => f p + census f tail

private def atHome (p : α) (v : Int) (q : α) : Int := if q = p then v else 0

private theorem census_at (homes : List α) (nd : homes.Nodup) (p : α) (v : Int) :
    census (atHome p v) homes = if p ∈ homes then v else 0 := by
  induction homes with
  | nil => simp [census]
  | cons q tail ih =>
    have hn := List.nodup_cons.mp nd
    by_cases h : q = p
    · subst q
      simp [census, atHome, ih hn.2, hn.1]
    · simp [census, atHome, h, ih hn.2, Ne.symm h]

omit [DecidableEq α] in
private theorem census_two (homes : List α) (f g k l : α → Int)
    (h : ∀ p, f p = g p + k p + l p) :
    census f homes = census g homes + census k homes + census l homes := by
  induction homes with
  | nil => simp [census]
  | cons q tail ih => simp only [census, ih, h q]; omega

private theorem repair_sum (x : α → Stock) (e : Edge α) (homes : List α) (nd : homes.Nodup)
    (hl : e.1 ∈ homes) (hr : e.2 ∈ homes) :
    census (fun p => stockLoad (repair x e p)) homes = census (fun p => stockLoad (x p)) homes := by
  by_cases acc : strict x e = true
  · have ne : e.1 ≠ e.2 := by
      intro eq
      cases h : x e.2 <;> simp [strict, eq, h, opposite] at acc
    let a : Int := 1 - (stockLoad (x e.1) : Int)
    let b : Int := 1 - (stockLoad (x e.2) : Int)
    have balance : a + b = 0 := by
      cases h : x e.1 <;> cases k : x e.2 <;> simp_all [a, b, strict, opposite, stockLoad]
    have loc (p : α) : (stockLoad (repair x e p) : Int) =
        (stockLoad (x p) : Int) + atHome e.1 a p + atHome e.2 b p := by
      by_cases h : p = e.1
      · subst p
        simp [repair, acc, touches, a, atHome, ne, stockLoad]
        omega
      · by_cases k : p = e.2
        · subst p
          simp [repair, acc, touches, b, atHome, h, stockLoad]
          omega
        · simp [repair, acc, touches, atHome, h, k]
    have total := census_two homes _ _ _ _ loc
    rw [census_at homes nd, census_at homes nd, if_pos hl, if_pos hr] at total
    omega
  · have quiet := Bool.eq_false_iff.mpr acc
    simp [repair, quiet]

/-- Every finite census containing the scheduled endpoints has the same
total sharp load before and after the sweep. -/
theorem settle_sum (homes : List α) (nd : homes.Nodup) (schedule : List (Edge α))
    (survey : ∀ e ∈ schedule, e.1 ∈ homes ∧ e.2 ∈ homes) (x : α → Stock) :
    census (fun p => stockLoad (settle x schedule p)) homes =
    census (fun p => stockLoad (x p)) homes := by
  induction schedule generalizing x with
  | nil => rfl
  | cons e tail ih =>
    have both := survey e (by simp)
    exact (ih (fun f hf => survey f (by simp [hf])) (repair x e)).trans
      (repair_sum x e homes nd both.1 both.2)

private theorem change_parity (schedule : List (Edge α)) (x y : α → Stock) (p : α) :
    (degree p (changes x y schedule) + capacity (settle x schedule p) +
    capacity (settle y schedule p)) % 2 = (capacity (x p) + capacity (y p)) % 2 := by
  induction schedule generalizing x y with
  | nil => simp [degree, changes, settle]
  | cons e tail ih =>
    have par := ih (repair x e) (repair y e)
    have ux := used_once x e p
    have uy := used_once y e p
    cases hx : strict x e <;> cases hy : strict y e <;> cases ht : touches e p <;>
      simp [changes, degree, settle, hx, hy, ht] at ux uy ⊢ <;> omega

private theorem settle_of_zero (schedule : List (Edge α)) (x y : α → Stock) (p : α)
    (same : x p = y p) (hz : degree p (changes x y schedule) = 0) :
    settle x schedule p = settle y schedule p := by
  induction schedule generalizing x y with
  | nil => exact same
  | cons e tail ih =>
    by_cases h : strict x e = strict y e
    · apply ih
      · simp [repair, h, same]
      · simpa [changes, h] using hz
    · cases ht : touches e p <;> simp_all [changes, degree, settle]
      exact ih _ _ (by simp [repair, ht, same]) hz

private theorem cap_le (s : Stock) : capacity s ≤ 1 := by cases s <;> decide

private theorem source_degree (schedule : List (Edge α)) (x y : α → Stock) (source : α)
    (away : ∀ p, p ≠ source → x p = y p) (changed : changes x y schedule ≠ []) :
    0 < degree source (changes x y schedule) := by
  have grow := changes_grow schedule x y (fun p => p = source) away
  cases he : changes x y schedule with
  | nil => contradiction
  | cons e tail =>
    rw [he] at grow
    have near : touches e source = true := by
      rcases grow.1 with h | h <;> simp [touches, h]
    simp [degree, near]
    omega

omit [DecidableEq α] in
private theorem census_zero (homes : List α) : census (fun _ => 0) homes = 0 := by
  induction homes <;> simp_all [census]

/-- A home gains one sharp unit exactly when it is an endpoint of the
nonempty changed-contact graph for a single vacancy-to-double switch. -/
theorem endpoint_gain (schedule : List (Edge α)) (source : α)
    (x y : α → Stock) (lo : x source = vacancy) (hi : y source = double)
    (away : ∀ p, p ≠ source → x p = y p) (changed : changes x y schedule ≠ []) (p : α) :
    (stockLoad (settle y schedule p) : Int) = (stockLoad (settle x schedule p) : Int) +
    (if degree p (changes x y schedule) = 1 then 1 else 0) := by
  have order (p) : stockLoad (x p) ≤ stockLoad (y p) := by
    by_cases h : p = source
    · simp [h, lo, hi, stockLoad]
    · simp [away p h]
  have origin := source_degree schedule x y source away changed
  have cap : capacity (x p) = capacity (y p) := by
    by_cases h : p = source
    · simp [h, lo, hi, capacity]
    · rw [away p h]
  have noTwo : ¬ (settle x schedule p = vacancy ∧ settle y schedule p = double) := by
    rintro ⟨hl, hr⟩
    have budget := change_budget schedule x y p
    have ux := cap_le (x p)
    have uy := cap_le (y p)
    rw [hl, hr] at budget
    change degree p (changes x y schedule) + 1 + 1 ≤ capacity (x p) + capacity (y p) at budget
    have hz : degree p (changes x y schedule) = 0 := by omega
    by_cases hp : p = source
    · subst p
      omega
    · have same := settle_of_zero schedule x y p (away p hp) hz
      simp [hl, hr] at same
  have bound := change_degree schedule x y p
  have small := cap_le (y p)
  have par := change_parity schedule x y p
  have ord := settle_order schedule x y order p
  rw [cap] at bound par
  cases hl : settle x schedule p <;> cases hr : settle y schedule p <;>
    simp_all [capacity, stockLoad] <;> first | omega | (split <;> omega)

/-- In the nonempty changed-contact graph of a single vacancy-to-double
switch, a census of degree-one homes, with each scheduled endpoint
represented once, is two. -/
theorem two_ends (homes : List α) (nd : homes.Nodup) (schedule : List (Edge α))
    (survey : ∀ e ∈ schedule, e.1 ∈ homes ∧ e.2 ∈ homes) (source : α) (hs : source ∈ homes)
    (x y : α → Stock) (lo : x source = vacancy) (hi : y source = double)
    (away : ∀ p, p ≠ source → x p = y p) (changed : changes x y schedule ≠ []) :
    census (fun p => if degree p (changes x y schedule) = 1 then 1 else 0) homes = 2 := by
  let tip (p : α) : Int := if degree p (changes x y schedule) = 1 then 1 else 0
  have finalInc (p) : (stockLoad (settle y schedule p) : Int) =
      (stockLoad (settle x schedule p) : Int) + tip p + 0 := by
    simpa [tip] using endpoint_gain schedule source x y lo hi away changed p
  have initialInc (p) : (stockLoad (y p) : Int) = (stockLoad (x p) : Int) +
      atHome source 2 p + 0 := by
    by_cases h : p = source
    · simp [h, atHome, hi, lo, stockLoad]
    · simp [atHome, h, away p h]
  have fin := census_two homes _ _ _ _ finalInc
  have ini := census_two homes _ _ _ _ initialInc
  rw [settle_sum homes nd schedule survey y, settle_sum homes nd schedule survey x, census_zero] at fin
  rw [census_at homes nd, if_pos hs, census_zero] at ini
  change census tip homes = 2
  omega

end OPH.ReciprocalSeam.FreeProbe
