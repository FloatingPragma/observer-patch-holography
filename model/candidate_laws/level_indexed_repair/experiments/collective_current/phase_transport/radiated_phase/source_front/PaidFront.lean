import Mathlib.Data.Set.Basic

/-! A local message can be retained or received from a previously informed payer.
At a native half-service, payers and receivers occupy opposite lanes, so splitting
the batch into its successive inlet positions retains every payer's frozen value. -/

namespace PaidFront

variable {V : Type*}

def step (links : V → V → Prop) (known : Set V) : Set V :=
  {v | v ∈ known ∨ ∃ u ∈ known, links u v}

theorem step_mono (links : V → V → Prop) {a b : Set V} (hab : a ⊆ b) :
    step links a ⊆ step links b := by
  intro v hv
  rcases hv with hv | ⟨u, hu, huv⟩
  · exact Or.inl (hab hv)
  · exact Or.inr ⟨u, hab hu, huv⟩

def flood (source : Set V) (links : ℕ → V → V → Prop) : ℕ → Set V
  | 0 => source
  | n + 1 => step (links n) (flood source links n)

/-- Every delivery protocol restricted to the same receipts is contained in
full copying, including at the first receipt where copying can be decoded. -/
theorem dominated (source : Set V) (links : ℕ → V → V → Prop)
    (informed : ℕ → Set V) (opening : informed 0 ⊆ source)
    (locality : ∀ n, informed (n+1) ⊆ step (links n) (informed n)) :
    ∀ n, informed n ⊆ flood source links n := by
  intro n
  induction n with
  | zero => exact opening
  | succ n ih => exact Set.Subset.trans (locality n) (step_mono (links n) ih)

/-- The matching upper bound: the copy-everywhere protocol obeys locality
with equality at every step. -/
theorem attainable (source : Set V) (links : ℕ → V → V → Prop) (n : ℕ) :
    flood source links (n+1) = step (links n) (flood source links n) := rfl

end PaidFront
