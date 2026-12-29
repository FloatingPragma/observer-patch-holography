import Mathlib.Tactic

namespace OPH.IsolatedWork

/-- Number of receipts at the named neighbour after n successful issues.
The first visit is at position d in the measured three-door turn. -/
def hits (d : ℕ) : ℕ → ℕ
  | 0 => 0
  | n + 1 => hits d n + if (n+1) % 3 = d % 3 then 1 else 0

theorem hits_eq (d n : ℕ) (first : 1 ≤ d) (inside : d ≤ 3) :
    hits d n = (n + (3-d))/3 := by
  induction n with
  | zero => simp only [hits, zero_add]; omega
  | succ n ih =>
    simp only [hits, ih]
    split <;> omega

/-- With s freely spendable units, g fresh grants and no new incoming
payments, up to s+g issues can be served. This is the threshold for the
(k+1)-st receipt by the same payee, including zero fresh grants. -/
theorem future_price (d k s g : ℕ) (first : 1 ≤ d) (inside : d ≤ 3) :
    k+1 ≤ hits d (s+g) ↔ d+3*k-s ≤ g := by
  rw [hits_eq d (s+g) first inside]
  omega

/-- Independent reserve readings matter: a single payee's whole price curve
is unchanged if its first issue and the available reserve both increase by one. -/
theorem reserve_phase_ambiguity (d k s : ℕ) :
    d+1 + 3*k - (s+1) = d + 3*k - s := by omega

end OPH.IsolatedWork
