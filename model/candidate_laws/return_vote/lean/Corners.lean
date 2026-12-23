import Certified

/-!
Whole-corner certification. Every addressed report in a failed corner is
blank. A fixed view may see several reports from the same corner, which
contributes exactly one factor to its certification probability.
-/
namespace ReturnVote
open SharedCommand
noncomputable section
set_option autoImplicit false

variable {C : Type} [Fintype C] [DecidableEq C]

/-- The spontaneous reference success probability on a pentagon or hexagon.
This counts raw matching ballots, before any majority repair. -/
def alpha (m : ℕ) : ℝ := (1 + 1 / 3 ^ (m - 1)) / 2 ^ m

theorem alpha_range (m : ℕ) (h : m = 5 ∨ m = 6) :
    0 < alpha m ∧ alpha m ≤ 1 := by
  rcases h with rfl | rfl <;> norm_num [alpha]

def bit (r : ℝ) (b : Bool) : ℝ := if b then r else 1 - r

def masks (r : C → ℝ) (m : C → Bool) := ∏ c, bit (r c) (m c)

theorem masks_prob (r : C → ℝ) (hr : ∀ c, 0 < r c ∧ r c ≤ 1) :
    Prob (masks r) := by
  constructor
  · intro m
    apply Finset.prod_nonneg
    intro c _
    unfold bit
    split
    · exact (hr c).1.le
    · exact sub_nonneg.mpr (hr c).2
  · unfold masks
    rw [← Fintype.prod_sum (κ := fun _ : C => Bool) (fun c b => bit (r c) b)]
    simp [bit]

def covers (s : Finset C) (m : C → Bool) : Bool := decide (∀ c ∈ s, m c = true)

theorem cover_iff (s : Finset C) (m : C → Bool) :
    covers s m = true ↔ ∀ c ∈ s, m c = true := by simp [covers]

/-- Integrate out the certification flags of corners outside the view. -/
theorem masks_pass (r : C → ℝ) (s : Finset C) :
    (∑ m : C → Bool, if covers s m then masks r m else 0) = ∏ c ∈ s, r c := by
  let g (c : C) (b : Bool) := if c ∈ s ∧ b = false then 0 else bit (r c) b
  have row (c : C) : (∑ b, g c b) = if c ∈ s then r c else 1 := by
    by_cases h : c ∈ s <;> simp [g, bit, h]
  rw [← Finset.prod_ite_mem_eq s r]
  simp_rw [← row]
  rw [Fintype.prod_sum (κ := fun _ : C => Bool) g]
  apply Finset.sum_congr rfl
  intro m _
  by_cases h : ∀ c ∈ s, m c = true
  · have keep : covers s m = true := (cover_iff s m).mpr h
    rw [if_pos keep]
    apply Finset.prod_congr rfl
    intro c _
    by_cases hc : c ∈ s
    · simp [g, h c hc]
    · simp [g, hc]
  · have drop : covers s m ≠ true := fun e => h ((cover_iff s m).mp e)
    rw [if_neg drop]
    obtain ⟨c, hn⟩ := not_forall.mp h
    have hc : c ∈ s := Classical.byContradiction fun hcs => hn (fun h1 => (hcs h1).elim)
    have hmc : m c ≠ true := fun e => hn (fun _ => e)
    symm
    apply Finset.prod_eq_zero (Finset.mem_univ c)
    cases e : m c with
    | false => simp [g, hc]
    | true => exact (hmc e).elim

variable {A V H P : Type} [DecidableEq A] [Fintype H]

/-- H is the type of feasible histories on the whole sphere. Its law may
correlate arbitrarily many addresses. A patch selects a fixed finite set of
addresses. One patch reads a complete book. -/
structure Screen (A V H P C : Type) [Fintype H] where
  law : H → ℝ
  prob : Prob law
  positive : ∀ h, 0 < law h
  word : H → A → V
  separates : Function.Injective word
  selected : P → Finset A
  complete : ∃ i, ∀ a, a ∈ selected i
  corner : A → C
  degree : C → ℕ
  regular : ∀ c, degree c = 5 ∨ degree c = 6
  weight : P → ℝ
  weightPos : ∀ i, 0 < weight i

variable (d : Screen A V H P C)

def visible (i : P) := (d.selected i).image d.corner

def record (i : P) (h : H) (a : A) : Option V :=
  if a ∈ d.selected i then some (d.word h a) else none

def raw (i : P) (z : H × (C → Bool)) (a : A) : Option V :=
  if z.2 (d.corner a) then record d i z.1 a else none

theorem readback (i : P) (h k : H) (m : C → Bool) :
    raw d i (k,m) = record d i h ↔
    record d i k = record d i h ∧ covers (visible d i) m = true := by
  have clean (hm : covers (visible d i) m = true) : raw d i (k,m) = record d i k := by
    funext a
    by_cases ha : a ∈ d.selected i
    · have e : m (d.corner a) = true :=
        ((cover_iff _ _).mp hm) _ (Finset.mem_image_of_mem d.corner ha)
      simp [raw, e]
    · simp [raw, record, ha]
  constructor
  · intro e
    have hm : covers (visible d i) m = true := by
      apply (cover_iff _ _).mpr
      intro c hc
      obtain ⟨a, ha, rfl⟩ := Finset.mem_image.mp hc
      have ea := congrFun e a
      cases v : m (d.corner a) with
      | false => simp [raw, record, ha, v] at ea
      | true => rfl
    exact ⟨(clean hm).symm.trans e, hm⟩
  · rintro ⟨e, hm⟩
    exact (clean hm).trans e

variable [Fintype A] [Fintype V] [DecidableEq V] [Fintype P] [DecidableEq P]

def cornerTest : Test H (C → Bool) (A → Option V) P where
  law := d.law
  masks := masks (fun c => alpha (d.degree c))
  lawProb := d.prob
  positive := d.positive
  masksProb := masks_prob _ (fun c => alpha_range _ (d.regular c))
  see := record d
  ballot := raw d
  pass i := covers (visible d i)
  witness := by
    obtain ⟨i, hi⟩ := d.complete
    refine ⟨i, fun h k he => d.separates ?_⟩
    funext a
    simpa [record, hi] using congrFun he a
  survives i := by
    rw [masks_pass]
    exact Finset.prod_pos (fun c _ => (alpha_range _ (d.regular c)).1)
  readback := readback d
  weight := d.weight
  weightPos := d.weightPos

theorem corner_ratio (i : P) (h : H) :
    provisional (cornerTest d) i (record d i h) =
      imageLaw (record d i) d.law (record d i h) *
        ∏ c ∈ visible d i, alpha (d.degree c) := by
  have e : success (cornerTest d) i = ∏ c ∈ visible d i, alpha (d.degree c) :=
    masks_pass (fun c => alpha (d.degree c)) (visible d i)
  have r := ratio (cornerTest d) i h
  rw [e] at r
  exact r

def cornerSpec := certifiedSpec (cornerTest d)

#print axioms corner_ratio
#print axioms cornerSpec
end
end ReturnVote
