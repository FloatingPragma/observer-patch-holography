import Std

namespace OPH.SourceTelemetry

/-- One home, from a known opening holding. The four indices are further
grants, local paid issues, local receipts and current holding. Each issue
retains one unit. Grants can arrive anywhere in the preparation. -/
inductive Book (opening : Nat) : Nat → Nat → Nat → Nat → Prop where
  | start : Book opening 0 0 0 opening
  | grant : Book opening g p r s → Book opening (g+1) p r (s+1)
  | receipt : Book opening g p r s → Book opening g p (r+1) (s+1)
  | issue : Book opening g p r (s+2) → Book opening g (p+1) r (s+1)

theorem balance (book : Book opening grants paid received holding) :
    opening + grants + received = holding + paid := by
  induction book <;> omega

/-- The local issue and receipt counts before a source's first question
recover all its grants if it opened with one and cleared back to one. -/
theorem settled_register (book : Book 1 grants paid received 1) :
    paid - received = grants := by
  have := balance book
  omega

/-- A reporter reading its whole journal since cold opening uses this
version. Exactly three units of its net payments came from the cold stock. -/
theorem cold_register (book : Book 4 grants paid received 1) :
    paid - received - 3 = grants := by
  have := balance book
  omega

/-- This yields the issue-budget hypothesis below from the payer's actual
post-clearance book immediately before a legal issue. -/
theorem query_issue_budget (book : Book 1 grants paid received (s+2)) :
    2 + paid ≤ 1 + grants + received := by
  have := balance book
  omega

/-- A finite issuance order is used only for induction. `earlier i` lists
the tickets already credited to the payer of issue i since the query began,
including their multiplicity. Older payments have cleared and cannot be on
this list. `enabled` is local conservation and the two-unit issue threshold
from a one-unit reserve. Only observer 0 receives fresh query funding.
It arms Q before issuing. On delivery, each recipient retains Q and includes
it on every later issue. A door directed to a collector creates no receipt.
No clock comparison, path selection or eventual delivery is assumed. -/
theorem query_prefix
    (n : Nat) (payer grants priorPaid : Nat → Nat)
    (earlier : Nat → List Nat) (Q : Nat → Prop)
    (past : ∀ i, i < n → ∀ j ∈ earlier i, j < i)
    (enabled : ∀ i, i < n →
      2 + priorPaid i ≤ 1 + grants i + (earlier i).length)
    (onlyZero : ∀ i, i < n → payer i ≠ 0 → grants i = 0)
    (armed : ∀ i, i < n → payer i = 0 → Q i)
    (retained : ∀ i, i < n → ∀ j ∈ earlier i, Q j → Q i) :
    ∀ i, i < n → Q i ∧ (payer i ≠ 0 → ∃ j ∈ earlier i, Q j) := by
  intro i
  induction i using Nat.strongRecOn with
  | ind i ih =>
    intro hi
    by_cases center : payer i = 0
    · exact ⟨armed i hi center, fun h => (h center).elim⟩
    · have canPay := enabled i hi
      rw [onlyZero i hi center] at canPay
      cases e : earlier i with
      | nil => simp [e] at canPay; omega
      | cons j tail =>
        have member : j ∈ earlier i := by simp [e]
        have lt := past i hi j member
        have tag := (ih j lt (Nat.lt_trans lt hi)).1
        exact ⟨retained i hi j member tag, fun _ => ⟨j, by simp, tag⟩⟩

/-- If one untagged receipt intervenes after clearance, the same local
counter can miss a real grant. The tagged question itself must be excluded. -/
example : Book 1 1 1 1 2 ∧ (1 : Nat) - 1 ≠ 1 :=
  ⟨.receipt (.issue (.grant .start)), by decide⟩

/-- A grant left unspent at readout gives the same two counts as no grant. -/
example : Book 1 1 0 0 2 ∧ Book 1 0 0 0 1 := ⟨.grant .start, .start⟩

/-- An extra local grant is counted in exactly the same way as the intended
one. With one unlabelled grant the bill fits either attribution. -/
example : Book 1 (1+0) 1 0 1 ∧ Book 1 (0+1) 1 0 1 :=
  ⟨.issue (.grant .start), .issue (.grant .start)⟩

end OPH.SourceTelemetry
