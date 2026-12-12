import Std

/-!
Sharp unread links. A history pair has integer colour and lower-current
differences C,L on oriented edges. For a response n/d, links agree when
n*C = d*L. All denominators here are positive. The leaf property of the
support is the graph hypothesis. No Hilbert-space or field dynamics axioms.
-/

namespace ReciprocalSeam.Forest

structure Stock where
  c : Int
  l : Int
  hc : 0 ≤ c
  hl : 0 ≤ l
  disjoint : c + l ≤ 1

def Bounds (a b : Int) : Prop :=
  -2 ≤ a ∧ a ≤ 2 ∧ -2 ≤ b ∧ b ≤ 2 ∧ -2 ≤ a+b ∧ a+b ≤ 2

theorem bounds (i j k m : Stock) :
    Bounds ((j.c-i.c)-(m.c-k.c)) ((j.l-i.l)-(m.l-k.l)) := by
  cases i; cases j; cases k; cases m
  dsimp [Bounds]
  omega

def Regular (n d : Int) : Prop :=
  0 < d ∧ n ≠ -2*d ∧ n ≠ -d ∧ 2*n ≠ -d ∧ n ≠ 0 ∧ n ≠ d

/-- All exceptional ratios come from two different changes at one site. -/
theorem local_unique {n d a b : Int} (h : Regular n d) (hb : Bounds a b)
    (he : n*a = d*b) : a = 0 ∧ b = 0 := by
  unfold Regular at h
  unfold Bounds at hb
  have A : a = -2 ∨ a = -1 ∨ a = 0 ∨ a = 1 ∨ a = 2 := by omega
  have B : b = -2 ∨ b = -1 ∨ b = 0 ∨ b = 1 ∨ b = 2 := by omega
  rcases A with h | h | h | h | h <;> rcases B with k | k | k | k | k <;>
    subst a <;> subst b <;> omega

/-- The two opening stocks agree in their inventories. -/
theorem fixed_unique {n d : Int} (hd : 0 < d) (hn : n ≠ 0) (hm : n ≠ -d)
    (j m : Stock) (he : n*(j.c-m.c) = d*(j.l-m.l)) :
    j.c-m.c = 0 ∧ j.l-m.l = 0 := by
  have hj := And.intro j.hc (And.intro j.hl j.disjoint)
  have hm' := And.intro m.hc (And.intro m.hl m.disjoint)
  generalize ha : j.c - m.c = a at he ⊢
  generalize hb : j.l - m.l = b at he ⊢
  have A : a = -1 ∨ a = 0 ∨ a = 1 := by omega
  have B : b = -1 ∨ b = 0 ∨ b = 1 := by omega
  rcases A with h | h | h <;> rcases B with k | k | k <;>
    rw [h, k] at he <;> omega

variable {V E : Type}

/-- Every nonempty edge subset has a leaf with one incident edge.
    Its divergence is the signed current on that edge. -/
def Leaves (D : (E → Int) → V → Int) : Prop :=
  ∀ S : E → Prop, (∃ e, S e) → ∃ v e, S e ∧
    ∀ f : E → Int, (∀ i, ¬ S i → f i = 0) → D f v = f e ∨ D f v = -f e

theorem no_current {D : (E → Int) → V → Int} (hf : Leaves D)
    {f : E → Int} (h : ∀ v, D f v = 0) : ∀ e, f e = 0 := by
  intro e
  by_cases he : f e = 0
  · exact he
  obtain ⟨v, i, hi, leaf⟩ := hf (fun j => f j ≠ 0) ⟨e, he⟩
  have hs := leaf f (by simp)
  have hz := h v
  omega

/-- Signed incidence commutes with integer scaling. -/
def Incidence (D : (E → Int) → V → Int) : Prop :=
  ∀ (n d : Int) (C L : E → Int), (∀ e, n*C e = d*L e) →
    ∀ v, n*D C v = d*D L v

theorem circulation {D : (E → Int) → V → Int} {C L : E → Int}
    (hd : Incidence D) (hb : ∀ v, Bounds (D C v) (D L v))
    {n d : Int} (h : Regular n d) (links : ∀ e, n*C e = d*L e) :
    ∀ v, D C v = 0 ∧ D L v = 0 :=
  fun v => local_unique h (hb v) (hd n d C L links v)

/-- This is the pairwise equality mask for the sharp link trace. -/
theorem forest_mask {D : (E → Int) → V → Int} {C L : E → Int}
    (hf : Leaves D) (hd : Incidence D) (hb : ∀ v, Bounds (D C v) (D L v))
    {n d : Int} (h : Regular n d) :
    (∀ e, n*C e = d*L e) ↔ ∀ e, C e = 0 ∧ L e = 0 := by
  constructor
  · intro links
    have h0 := circulation hd hb h links
    exact fun e => ⟨no_current hf (fun v => (h0 v).1) e,
                    no_current hf (fun v => (h0 v).2) e⟩
  · intro zero e
    rw [(zero e).1, (zero e).2, Int.mul_zero, Int.mul_zero]

/-- A pair surviving at one third but not at a comparison setting. -/
theorem third {D : (E → Int) → V → Int} {C L : E → Int}
    (hd : Incidence D) (hb : ∀ v, Bounds (D C v) (D L v))
    (links : ∀ e, C e = 3*L e) {n d : Int}
    (apart : ∃ e, n*C e ≠ d*L e) :
    (∀ v, D C v = 0 ∧ D L v = 0) ∧ (∃ e, L e ≠ 0) ∧
    (∀ e, L e ≠ 0 → C e ≤ -3 ∨ 3 ≤ C e) := by
  refine ⟨circulation hd hb (n := 1) (d := 3) (by unfold Regular; decide) ?_, ?_, ?_⟩
  · simpa using links
  · obtain ⟨e, ne⟩ := apart
    refine ⟨e, fun h => ne ?_⟩
    rw [links e, h, Int.mul_zero, Int.mul_zero, Int.mul_zero]
  · intro e ne
    have := links e
    omega


/-- Contributions from the second history carry the opposite sign. -/
theorem contact_sum (xs : List Int) (h : ∀ a ∈ xs, -1 ≤ a ∧ a ≤ 1) :
    -(xs.length : Int) ≤ xs.sum ∧ xs.sum ≤ (xs.length : Int) := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have ha := h a (by simp)
    have hx := ih (fun x hx => h x (by simp [hx]))
    simp only [List.sum_cons, List.length_cons, Int.natCast_add, Int.natCast_one]
    omega

theorem contacts_on_active_edge {c l : Int} (xs : List Int)
    (h : ∀ a ∈ xs, -1 ≤ a ∧ a ≤ 1) (total : xs.sum = c + l)
    (links : c = 3*l) (active : l ≠ 0) : 4 ≤ xs.length := by
  have := contact_sum xs h
  omega

end ReciprocalSeam.Forest
