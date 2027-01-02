import Std

namespace JobPrice

/-- A site's book, projected to holdings, ready destination, incoming count
    (including direct grants), and recipients in reverse order. The ready
    destination after each payment can be arbitrary. An intake can change
    the ready destination only at a vacancy in this projection. -/
inductive Book (initial first : Nat) : Nat → Nat → Nat → List Nat → Prop
  | start : Book initial first initial first 0 []
  | admit {n d a p} : Book initial first n d a p →
      Book initial first (n + 1) d (a + 1) p
  | redirect {d a p} (e : Nat) : Book initial first 0 d a p →
      Book initial first 0 e a p
  | pay {n d a p} (e : Nat) : Book initial first (n + 2) d a p →
      Book initial first (n + 1) e a (d :: p)

variable {s f n d a : Nat} {p : List Nat}

theorem balance (h : Book s f n d a p) : s + a = n + p.length := by
  induction h with
  | start => simp
  | admit _ ih | redirect _ _ ih => omega
  | pay _ _ ih => simp only [List.length_cons]; omega

theorem resident (h : Book s f n d a p) :
    0 < s ∨ 0 < a ∨ p ≠ [] → 0 < n := by
  induction h with
  | start => simp
  | admit | pay => omega
  | redirect _ _ ih => exact ih

/-- Sum over any list of the remaining stations, pairing opening and
    closing inventories. The opening must already have cleared. -/
theorem retained (sites : List (Nat × Nat))
    (books : ∀ z ∈ sites, z.1 ≤ 1 ∧ ∃ f d a p, Book z.1 f z.2 d a p) :
    (sites.map Prod.fst).sum ≤ (sites.map Prod.snd).sum := by
  induction sites with
  | nil => simp
  | cons z tail ih =>
    obtain ⟨stable, _, _, _, _, record⟩ := books z (by simp)
    have small : z.1 ≤ z.2 := by
      by_cases occupied : 0 < z.1
      · have := resident record (Or.inl occupied)
        omega
      · omega
    simp only [List.map_cons, List.sum_cons]
    exact Nat.add_le_add small (ih (fun x hx => books x (List.mem_cons_of_mem _ hx)))

/-- Additional receipts, even simultaneous ones, cannot redirect an
    already occupied receiver before it makes its first payment. -/
theorem first_recipient (h : Book 1 f n d a p) :
    (p = [] ∧ d = f) ∨ f ∈ p := by
  induction h with
  | start => simp
  | admit _ ih => exact ih
  | redirect _ before _ =>
    have := resident before (Or.inl (by decide))
    omega
  | pay _ _ ih =>
    right
    rcases ih with ⟨_, rfl⟩ | seen
    · simp
    · exact List.mem_cons_of_mem _ seen

/-- After the probes, track M, W and the initially vacant payee.
    A success requires M to have paid (possibly already at probe time),
    W to pay and the payee to receive. Other sites together retain at least
    their opening inventory, plus any forced additional occupancies. One of
    the grants comes from the closing budget. -/
theorem job_bound {m w m' w' o' other other' extra bid loss : Nat}
    {fm fw fo dm dw dout am aw ao : Nat} {pm pw po : List Nat}
    (meter : Book m fm m' dm am pm)
    (witness : Book w fw w' dw aw pw)
    (payee : Book 0 fo o' dout ao po)
    (paidM : 0 < m ∨ pm ≠ []) (paidW : pw ≠ []) (received : 0 < ao)
    (kept : other + extra ≤ other')
    (cash : m + w + other + bid + 1 = m' + w' + o' + other' + loss) :
    2 + extra ≤ m + w + bid := by
  have mpos := resident meter (paidM.imp_right Or.inr)
  have wpos := resident witness (Or.inr (Or.inr paidW))
  have opos := resident payee (Or.inr (Or.inl received))
  omega

/-- M's ready destination is the occupied side station, whose ready
    destination is the vacant spill site. The two link hypotheses are
    reciprocal receipts. Clearance at the side station is essential. -/
theorem forward_spill {side spill m' r' x' dm dr dx fx am ar ax : Nat}
    {pm pr px : List Nat}
    (meter : Book 1 side m' dm am pm) (issued : pm ≠ [])
    (toSide : side ∈ pm → 0 < ar)
    (relay : Book 1 spill r' dr ar pr) (cleared : r' ≤ 1)
    (toSpill : spill ∈ pr → 0 < ax)
    (outlet : Book 0 fx x' dx ax px) : 0 < x' := by
  have sidePaid := (first_recipient meter).resolve_left (fun h => issued h.1)
  have arpos := toSide sidePaid
  have bal := balance relay
  have spillPaid := (first_recipient relay).resolve_left (by
    intro h
    rw [h.1, List.length_nil] at bal
    omega)
  exact resident outlet (Or.inr (Or.inl (toSpill spillPaid)))

/-- Apply job_bound with the verified post-probe occupancies (M,W).
    Neither a common endpoint nor a linear valuation of the captures occurs. -/
theorem ordinary_and_controls {blank a b ab back forward : Nat}
    (p0 : 2 + 0 ≤ 0 + 0 + blank)
    (pA : 2 + 0 ≤ 1 + 0 + a) (pB : 2 + 0 ≤ 1 + 0 + b)
    (pAB : 2 + 0 ≤ 1 + 1 + ab)
    (pBack : 2 + 0 ≤ 1 + 0 + back) (pForward : 2 + 1 ≤ 1 + 0 + forward)
    (wins : blank ≤ 2 ∧ a ≤ 1 ∧ b ≤ 1 ∧ ab ≤ 0 ∧ back ≤ 1 ∧ forward ≤ 2) :
    blank = 2 ∧ a = 1 ∧ b = 1 ∧ ab = 0 ∧ back = 1 ∧ forward = 2 ∧
      blank - ab = (blank - a) + (blank - b) := by
  omega

end JobPrice
