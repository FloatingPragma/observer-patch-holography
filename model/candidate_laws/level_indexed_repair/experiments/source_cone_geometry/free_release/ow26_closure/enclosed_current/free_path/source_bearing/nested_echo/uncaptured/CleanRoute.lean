import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
A single excess follows numbered payment doors through occupied working homes
until a working vacancy retains it. Can an earlier cleared purchase have sent
a payment from somewhere on that route if the complete route repeats?

`Release` describes the two signed science comparisons on the same numbered
wiring, from the same home to the same working vacancy. Its prefix counts
advance at every occurrence, allowing the route to revisit a home. The intervening
purchases are nonnegative grants and ordinary payments, with a receipt at each
payee. A local issue requires at least two units in its home just beforehand.
The claim concerns the finitely recorded route; it makes no distance or time
assignment. Stopping at a grounded outlet has a different terminal condition.
-/
namespace CleanRoute

/-- The local account counts all incoming transfers and granted units as credits.
Each intervening issue must be legal on this home's actual prefix. -/
inductive Account (opening : ℕ) : ℕ → ℕ → ℕ → Prop where
  | empty : Account opening 0 0 opening
  | credit {c n f} (past : Account opening c n f) : Account opening (c+1) n (f+1)
  | issue {c n f} (past : Account opening c n f) (ready : 2 ≤ f) :
      Account opening c (n+1) (f-1)

private theorem balance {o c n f : ℕ} (book : Account o c n f) :
    f + n = o + c := by
  induction book with
  | empty => omega
  | credit _ ih => omega
  | issue _ ready ih => omega

private theorem vacant_no_credit {o c n f : ℕ} (book : Account o c n f)
    (vacant : f = 0) : c = 0 := by
  cases book <;> omega

variable {V : Type*} [DecidableEq V]

/-- A numbered local door, including its value in a three-door cycle. -/
abbrev Step (V : Type*) := V × Fin 3

def port (phase index : ℕ) : Fin 3 := ⟨(phase+index)%3, by omega⟩

def advance (visits : V → ℕ) (payer : V) : V → ℕ :=
  fun v => visits v + if v = payer then 1 else 0

/-- Match each source, numbered port and payee, advancing the science prefix
at the current payer. Ending the list matches the named catcher exactly. -/
def Walk (door : V → Fin 3 → V) (phase visits : V → ℕ) (here stop : V) :
    List (Step V) → Prop
  | [] => here = stop
  | (u,d) :: tail => u = here ∧ d = port (phase u) (visits u) ∧
      Walk door phase (advance visits u) (door u d) stop tail

structure Release (door : V → Fin 3 → V) (phase stock : V → ℕ)
    (origin stop : V) (route : List (Step V)) : Prop where
  path : Walk door phase (fun _ => 0) origin stop route
  occupied : ∀ e ∈ route, stock e.1 = 1
  vacant : stock stop = 0

/-- Count the receipts owed by a payer's actual prefix of numbered issues. -/
def paidTo (door : V → Fin 3 → V) (phase issues : V → ℕ) (payer receiver : V) : ℕ :=
  ((Finset.range (issues payer)).filter fun i =>
    door payer (port (phase payer) i) = receiver).card

private theorem receipt_on_turn (door : V → Fin 3 → V) (phase issues : V → ℕ)
    (u : V) (d : Fin 3) (turn : 3 ≤ issues u) :
    0 < paidTo door phase issues u (door u d) := by
  let i := (d.val + 3 - phase u % 3) % 3
  have di : port (phase u) i = d := by
    apply Fin.ext
    dsimp [port, i]
    omega
  unfold paidTo
  apply Finset.card_pos.mpr
  refine ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_range.mpr ?_, ?_⟩⟩
  · dsimp [i]
    omega
  · rw [di]

private theorem matched_turns (door : V → Fin 3 → V) (phase issues : V → ℕ)
    (route : List (Step V)) (visits : V → ℕ) (here stop : V)
    (before : Walk door phase visits here stop route)
    (later : Walk door (fun v => phase v + issues v) visits here stop route) :
    ∀ e ∈ route, issues e.1 % 3 = 0 := by
  induction route generalizing visits here with
  | nil => simp
  | cons first tail ih =>
    rcases first with ⟨u, d⟩
    rcases before with ⟨_, h₁, t₁⟩
    rcases later with ⟨_, h₂, t₂⟩
    intro e mem
    rcases List.mem_cons.mp mem with he | he
    · subst e
      have eq := congrArg Fin.val (h₁.symm.trans h₂)
      dsimp [port] at eq ⊢
      omega
    · exact ih _ _ t₁ t₂ e he

variable [Fintype V]

private theorem clean_suffix (door : V → Fin 3 → V)
    (phase opening issues credits grants finish : V → ℕ)
    (localBook : ∀ v, Account (opening v) (credits v) (issues v) (finish v))
    (paired : ∀ v, credits v = grants v + ∑ u, paidTo door phase issues u v)
    (stop : V) (vacant : finish stop = 0) (route : List (Step V))
    (visits : V → ℕ) (here : V) (path : Walk door phase visits here stop route)
    (occupied : ∀ e ∈ route, opening e.1 = 1)
    (cleared : ∀ e ∈ route, finish e.1 ≤ 1)
    (turn : ∀ e ∈ route, issues e.1 % 3 = 0) :
    credits here = 0 ∧ ∀ e ∈ route, issues e.1 = 0 := by
  induction route generalizing visits here with
  | nil =>
    change here = stop at path
    subst here
    exact ⟨vacant_no_credit (localBook _) vacant, by simp⟩
  | cons first tail ih =>
    rcases first with ⟨u, d⟩
    obtain ⟨rfl, _, next⟩ := path
    obtain ⟨noReceipt, rest⟩ := ih _ _ next
      (fun e he => occupied e (List.mem_cons_of_mem _ he))
      (fun e he => cleared e (List.mem_cons_of_mem _ he))
      (fun e he => turn e (List.mem_cons_of_mem _ he))
    have part : paidTo door phase issues u (door u d) ≤
        ∑ w, paidTo door phase issues w (door u d) :=
      Finset.single_le_sum (fun w _ => Nat.zero_le (paidTo door phase issues w (door u d)))
        (Finset.mem_univ u)
    have whole := paired (door u d)
    have mod3 := turn (u,d) (by simp)
    change issues u % 3 = 0 at mod3
    have quiet : issues u = 0 := by
      by_contra positive
      have changed := receipt_on_turn door phase issues u d (by omega)
      omega
    have stock₀ := occupied (u,d) (by simp)
    have stock₁ := cleared (u,d) (by simp)
    change opening u = 1 at stock₀
    change finish u ≤ 1 at stock₁
    have ledger := balance (localBook u)
    refine ⟨by omega, ?_⟩
    intro e mem
    rcases List.mem_cons.mp mem with rfl | he
    · exact quiet
    · exact rest e he

/-- A cleared ordinary prepayment between matched complete single-grant routes
has zero issues at every emitting home, even on a route with repeated homes.
The independent calibration and science runs start from the same opening.
The later run uses the phases advanced by the actual intervening issues. -/
theorem identical_complete_route (door : V → Fin 3 → V)
    (phase opening issues credits grants finish : V → ℕ)
    (localBook : ∀ v, Account (opening v) (credits v) (issues v) (finish v))
    (paired : ∀ v, credits v = grants v + ∑ u, paidTo door phase issues u v)
    (origin stop : V) (route : List (Step V))
    (before : Release door phase opening origin stop route)
    (later : Release door (fun v => phase v + issues v) finish origin stop route) :
    ∀ e ∈ route, issues e.1 = 0 := by
  have turns := matched_turns door phase issues route _ origin stop before.path later.path
  exact (clean_suffix door phase opening issues credits grants finish localBook paired
    stop later.vacant route _ origin before.path before.occupied
    (fun e he => Nat.le_of_eq (later.occupied e he)) turns).2

assert_no_sorry identical_complete_route

end CleanRoute
