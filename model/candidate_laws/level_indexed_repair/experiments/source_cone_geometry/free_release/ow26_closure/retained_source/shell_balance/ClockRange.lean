import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.SourceEcho

/-- Ordered receipts alone bound three disjoint local intervals in any common
date assignment. Their dates need no shared origin on the native books. -/
theorem nested_clocks (w b₁ b₂ a₂ a₃ c₁ c₂ w' : ℝ)
    (start : w ≤ b₁) (ba : b₂ ≤ a₂) (ac : a₃ ≤ c₁) (finish : c₂ ≤ w') :
    (b₂ - b₁) + (a₃ - a₂) + (c₂ - c₁) ≤ w' - w := by
  linarith

/-- Time units for lengths are one-way minimum flight times. The hypotheses
apply to stationary markers in a common inertial laboratory description. -/
theorem clock_and_range (w b₁ a₁ b₂ a₂ a₃ c₁ c₂ b₃ w' wb ab ac cb : ℝ)
    (outward : wb ≤ b₁ - w) (viaA : ab ≤ a₁ - b₁)
    (backB : ab ≤ b₂ - a₁) (towardsA : ab ≤ a₂ - b₂)
    (atA : a₂ ≤ a₃) (towardsC : ac ≤ c₁ - a₃)
    (atC : c₁ ≤ c₂) (towardsB : cb ≤ b₃ - c₂)
    (home : wb ≤ w' - b₃) :
    2 * wb + ab + ac + cb + (b₂ - b₁) + (a₃ - a₂) + (c₂ - c₁) ≤ w' - w ∧
    2 * wb + 3 * ab + ac + cb ≤ w' - w := by
  constructor <;> linarith

theorem two_sides (wb ab ac cb duration : ℝ)
    (route : 2 * wb + 3 * ab + ac + cb ≤ duration)
    (triangle : cb ≤ ab + ac) (ab_nonneg : 0 ≤ ab) :
    wb + cb ≤ duration / 2 := by
  linarith

assert_no_sorry nested_clocks
assert_no_sorry clock_and_range
assert_no_sorry two_sides

section SingleGrant

variable {V : Type*} [DecidableEq V]

def unitAt (site k : V) : ℤ := if k = site then 1 else 0

/-- A single grant followed by ordinary payments. Allow any door so the
conclusion applies, in particular, to turns selected by the reference law. -/
inductive Paid (base : V → ℤ) (start : V) : (V → ℤ) → V → List V → Prop where
  | funded : Paid base start (fun k => base k + unitAt start k) start []
  | send {stock carrier payers} (past : Paid base start stock carrier payers)
      (payer payee : V) (ready : 2 ≤ stock payer) :
      Paid base start (fun k => stock k - unitAt payer k + unitAt payee k)
        payee (payer :: payers)

/-- All payers, even on a revisiting echo path, held a unit before the grant.
A vacancy can receive the grant but cannot send it on. -/
theorem payer_was_filled {base : V → ℤ} (quiet : ∀ k, base k ≤ 1)
    {start stock carrier payers} (shot : Paid base start stock carrier payers) :
    (∀ k, stock k = base k + unitAt carrier k) ∧ (∀ k ∈ payers, base k = 1) := by
  induction shot with
  | funded => exact ⟨fun _ => rfl, by simp⟩
  | @send stock carrier payers past payer payee ready ih =>
    have h := ih.1 payer
    have q := quiet payer
    have same : payer = carrier := by
      by_contra ne
      simp [unitAt, ne] at h
      omega
    subst carrier
    have full : base payer = 1 := by
      simp [unitAt] at h
      omega
    constructor
    · intro k
      change stock k - unitAt payer k + unitAt payee k = base k + unitAt payee k
      rw [ih.1 k]
      simp
    · intro k hk
      rcases List.mem_cons.mp hk with eq | earlier
      · simpa [eq] using full
      · exact ih.2 k earlier

assert_no_sorry payer_was_filled

end SingleGrant

end OPH.SourceEcho
