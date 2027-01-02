/-!
OW-04. Stock projection of the free service in SPEC.md.

V indexes working registers. A target is a register or the collector (none).
The three targets are listed starting at the current hand. They may change
after every visit, so the proof covers any graph and any hand rotations.
In the reference law each register retains one unit. Here the threshold c
may be any natural number, independently at each register.

We count service steps for induction only. No elapsed time, survival past
collection or interpretation as a particular particle follows from this proof.
-/

namespace FreePersistence

variable {V : Type} [DecidableEq V]

def receive (s : V → Nat) : Option V → V → Nat
  | none => s
  | some v => fun i => if i = v then s i + 1 else s i

def debit (s : V → Nat) (p : V) (n : Nat) : V → Nat :=
  fun i => if i = p then s i - n else s i

def count (c s : V → Nat) (p : V) : Nat := min 3 (s p - c p)

/-- Deduct the entire issue before posting receipts in hand order. -/
def issue (s : V → Nat) (p : V) (a b d : Option V) (n : Nat) : V → Nat :=
  let r := debit s p n
  match n with
  | 0 => r
  | 1 => receive r a
  | 2 => receive (receive r a) b
  | _ => receive (receive (receive r a) b) d

/-- Stock histories without admissions. An idle half makes no change.
    Different payers in one lane can be serialized because receipts go to
    the other lane. In the one-surplus case there is at most one payer. -/
inductive Free (c start : V → Nat) : Nat → (V → Nat) → Prop
  | opening : Free c start 0 start
  | idle {k s} : Free c start k s → Free c start (k + 1) s
  | paid {k s} (p : V) (a b d : Option V) :
      Free c start k s → c p < s p →
      Free c start (k + 1) (issue s p a b d (count c s p))

def Clear (c s : V → Nat) : Prop := ∀ i, s i ≤ c i

private theorem receive_le (s : V → Nat) (a : Option V) (i : V) :
    s i ≤ receive s a i := by
  cases a with
  | none => exact Nat.le_refl _
  | some v => simp only [receive]; split <;> omega

private theorem floor_step {c s : V → Nat} (full : ∀ i, c i ≤ s i)
    (p : V) (a b d : Option V) (i : V) :
    c i ≤ issue s p a b d (count c s p) i := by
  have floor : c i ≤ debit s p (count c s p) i := by
    by_cases h : i = p
    · subst i
      have := full p
      simp [debit, count]
      omega
    · simpa [debit, h] using full i
  generalize count c s p = n at floor ⊢
  match n with
  | 0 => exact floor
  | 1 => exact Nat.le_trans floor (receive_le _ a i)
  | 2 => exact Nat.le_trans (Nat.le_trans floor (receive_le _ a i)) (receive_le _ b i)
  | _ + 3 => exact Nat.le_trans (Nat.le_trans (Nat.le_trans floor
      (receive_le _ a i)) (receive_le _ b i)) (receive_le _ d i)

/-- Starting at or above threshold everywhere, every cleared preparation
    has exactly the threshold stock at every working register. -/
theorem saturated {c start s : V → Nat} {k : Nat}
    (full : ∀ i, c i ≤ start i) (run : Free c start k s) (done : Clear c s) :
    s = c := by
  have floor : ∀ i, c i ≤ s i := by
    clear done
    induction run with
    | opening => exact full
    | idle _ ih => exact ih
    | paid p a b d _ _ ih => exact floor_step ih p a b d
  exact funext fun i => Nat.le_antisymm (done i) (floor i)

theorem active_iff (c : V → Nat) (a : Option V) (i : V) :
    c i < receive c a i ↔ a = some i := by
  cases a with
  | none => simp [receive]
  | some v =>
    by_cases h : i = v
    · simp [receive, h]
    · simp [receive, h, Ne.symm h]

/-- Before intake the sender is back at capacity. Exactly one issue goes
    through the current door. A working target becomes the next payer,
    while the collector restores the cleared stock. -/
theorem one_issue (c : V → Nat) (p : V) (a b d : Option V) :
    let s := receive c (some p)
    count c s p = 1 ∧ debit s p 1 = c ∧
      issue s p a b d (count c s p) = receive c a := by
  have one : count c (receive c (some p)) p = 1 := by simp [count, receive]
  have paid : debit (receive c (some p)) p 1 = c := by
    funext i
    by_cases h : i = p <;> simp [receive, debit, h]
  exact ⟨one, paid, by simp [one, issue, paid]⟩

/-- Every finite free prefix has exactly the cleared profile, or one
    additional unit at one working register. -/
theorem one_surplus {c s : V → Nat} {p : V} {k : Nat}
    (run : Free c (receive c (some p)) k s) :
    ∃ a : Option V, s = receive c a := by
  induction run with
  | opening => exact ⟨some p, rfl⟩
  | idle _ ih => exact ih
  | paid q a b d _ active ih =>
    obtain ⟨v, rfl⟩ := ih
    have hv := (active_iff c v q).mp active
    subst v
    exact ⟨a, (one_issue c q a b d).2.2⟩

theorem no_branching {c s : V → Nat} {p i j : V} {k : Nat}
    (run : Free c (receive c (some p)) k s)
    (left : c i < s i) (right : c j < s j) : i = j := by
  obtain ⟨v, rfl⟩ := one_surplus run
  exact Option.some.inj (((active_iff c v i).mp left).symm.trans
    ((active_iff c v j).mp right))

/-- Changed law at threshold one. Pay both units at stock two. The same
    opening and first two doors now leave two different eligible payers. -/
theorem two_issue_branches (p i j : V) (d : Option V)
    (pi : p ≠ i) (pj : p ≠ j) (ij : i ≠ j) :
    let s := receive (fun _ : V => 1) (some p)
    let t := issue s p (some i) (some j) d 2
    s p = 2 ∧ t p = 0 ∧ t i = 2 ∧ t j = 2 := by
  simp [issue, debit, receive, pi, pj, ij, pi.symm, pj.symm, ij.symm]

/-- A separate, conditional local test. With no incoming payments during
    each clearance, send n is the next issue and out n is the total issued
    from stock n. Compare one deposit of four with two deposits of two,
    clearing between them. Equality of the two output totals forces the
    first issue at stock two, within the stated class of services. -/
theorem forced_at_two (send out : Nat → Nat)
    (stabilize : ∀ n, out n = if send n = 0 then 0 else send n + out (n - send n))
    (quiet0 : send 0 = 0) (quiet1 : send 1 = 0)
    (positive : 0 < send 2) (funded : send 2 ≤ 2) (turn : send 4 = 3)
    (batch : out 4 = out 2 + out (2 - out 2 + 2)) :
    send 2 = 1 := by
  have out0 : out 0 = 0 := by simpa [quiet0] using stabilize 0
  have out1 : out 1 = 0 := by simpa [quiet1] using stabilize 1
  have out4 : out 4 = 3 := by simpa [turn, out1] using stabilize 4
  by_cases both : send 2 = 2
  · have out2 : out 2 = 2 := by simpa [both, out0] using stabilize 2
    simp [out4, out2] at batch
  · omega

/-- Empirical version. Each register can have its own arbitrary batch
    rule, and we can pick a fresh rule after every step, e.g. for the
    hand then showing. Only counts at balances one and two are used.
    Targets and all other balances are unconstrained. -/
theorem measured_step (f : V → Nat → Nat)
    (quiet : ∀ i, f i 1 = 0) (observed : ∀ i, f i 2 = 1)
    (x : Option V) (p : V) (a b d : Option V)
    (active : 0 < f p (receive (fun _ => 1) x p)) :
    x = some p ∧ f p (receive (fun _ => 1) x p) = 1 ∧
      issue (receive (fun _ => 1) x) p a b d (f p (receive (fun _ => 1) x p)) =
        receive (fun _ => 1) a := by
  have hx : x = some p := by
    cases x with
    | none => simp [receive, quiet] at active
    | some v =>
        by_cases hv : p = v
        · simp [hv]
        · simp [receive, hv, quiet] at active
  subst x
  have one : f p (receive (fun _ => 1) (some p) p) = 1 := by
    simpa [receive] using observed p
  have step := one_issue (fun _ => 1) p a b d
  exact ⟨rfl, one, by simpa only [one, step.1] using step.2.2⟩

end FreePersistence
