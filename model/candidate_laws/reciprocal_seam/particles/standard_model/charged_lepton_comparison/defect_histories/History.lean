import Mathlib.Tactic

namespace ReciprocalSeam.DefectHistories

abbrev Load := Fin 3

def pair (a b : Load) : Load × Load :=
  if (a = 2 ∧ b = 0) ∨ (a = 0 ∧ b = 2) then (1,1) else (a,b)

structure Contact where
  left : ℕ
  right : ℕ
  apart : left ≠ right

abbrev Ledger := ℕ → Load

def service (s : Contact) (v : Ledger) : Ledger :=
  let result := pair (v s.left) (v s.right)
  fun x => if x = s.left then result.1 else if x = s.right then result.2 else v x

def One (v w : Ledger) (p : ℕ) : Prop :=
  (w p).val = (v p).val + 1 ∧ ∀ x, x ≠ p → w x = v x

abbrev onePair (a b : Load × Load) : Prop :=
  (b.1.val = a.1.val + 1 ∧ b.2 = a.2) ∨ (b.2.val = a.2.val + 1 ∧ b.1 = a.1)

theorem local_one : ∀ a b c d : Load, onePair (a,b) (c,d) →
    onePair (pair a b) (pair c d) := by decide

/-- Two runs have the same appointment and differ by one positive unit.
The excess either stays or crosses that very contact. -/
theorem move (s : Contact) {v w : Ledger} {p : ℕ} (h : One v w p) :
    ∃ q, One (service s v) (service s w) q ∧
      (q = p ∨ (p = s.left ∧ q = s.right) ∨ (p = s.right ∧ q = s.left)) := by
  have ne := s.apart
  by_cases same : p ≠ s.left ∧ p ≠ s.right
  · have l := h.2 _ (Ne.symm same.1)
    have r := h.2 _ (Ne.symm same.2)
    refine ⟨p, ⟨?_, ?_⟩, Or.inl rfl⟩
    · simpa [service,same.1,same.2] using h.1
    · intro x hx
      simp [service,l,r,h.2 x hx]
  have touch : p = s.left ∨ p = s.right := by tauto
  have one : onePair (v s.left,v s.right) (w s.left,w s.right) := by
    rcases touch with rfl | rfl
    · exact Or.inl ⟨h.1,h.2 _ (Ne.symm ne)⟩
    · exact Or.inr ⟨h.1,h.2 _ ne⟩
  rcases local_one _ _ _ _ one with hl | hr
  · refine ⟨s.left, ⟨?_, ?_⟩, by tauto⟩
    · simpa [service] using hl.1
    · intro x hx
      by_cases right : x = s.right
      · simpa [service,hx,right, Ne.symm ne] using hl.2
      · simp [service,hx,right,h.2 x (by grind)]
  · refine ⟨s.right, ⟨?_, ?_⟩, by tauto⟩
    · simpa [service,Ne.symm ne] using hr.1
    · intro x hx
      by_cases left : x = s.left
      · simpa [service,left] using hr.2
      · simp [service,hx,left,h.2 x (by grind)]

def readings (v : Ledger) : List Contact → Ledger
  | [] => v
  | s::tail => readings (service s v) tail

/-- The single excess cannot split on any finite prefix of a shared schedule. -/
theorem one_after (ss : List Contact) {v w : Ledger} {p : ℕ} (h : One v w p) :
    ∃ q, One (readings v ss) (readings w ss) q := by
  induction ss generalizing p v w with
  | nil => exact ⟨p,h⟩
  | cons s ss ih =>
    obtain ⟨q,hq,_⟩ := move s h
    exact ih hq

/-- Two opposite one-unit edits compare two histories to one common lower ledger.
If their endpoints coincide, the loads agree at every station. -/
theorem meet {base v w : Ledger} {p : ℕ} (hv : One base v p) (hw : One base w p) :
    v = w := by
  funext i
  by_cases h : i = p
  · subst i
    exact Fin.ext (hv.1.trans hw.1.symm)
  · exact (hv.2 i h).trans (hw.2 i h).symm

/-- Contract a weak input x,y and a strict pair (01-10)/√2 against the
normalized 01-10 comparison on the two left sites. The factors of 1/√2
combine to 1/2. The two residual amplitudes have the same sign. -/
noncomputable def oddContraction (x y : ℂ) : ℂ × ℂ :=
  ((x * (-1) - y * 0) / 2, (x * 0 - y * 1) / 2)

theorem two_pairs (x y : ℂ) :
    oddContraction (oddContraction x y).1 (oddContraction x y).2 = (x/4,y/4) := by
  apply Prod.ext <;> simp [oddContraction] <;> ring

theorem two_flags (x y : ℂ) (unit : Complex.normSq x + Complex.normSq y = 1) :
    Complex.normSq (x/4) + Complex.normSq (y/4) = 1/16 := by
  simp [map_div₀, Complex.normSq_ofNat]
  linarith

end ReciprocalSeam.DefectHistories
