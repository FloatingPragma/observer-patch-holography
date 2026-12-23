import ReturnVoteProjection

/-!
Finite A3 reduction. The reference joint experiment consists of a feasible
word and independent provisional failures of certification. Per-view survival must be
certified by the observation itself. No KL ratios or optimizer are assumed.
-/
namespace ReturnVote
open SharedCommand
noncomputable section
set_option autoImplicit false

variable {H M X P : Type} [Fintype H] [Fintype M] [Fintype X] [Fintype P]
    [DecidableEq X] [DecidableEq P]

def imageLaw (f : H → X) (p : H → ℝ) (x : X) : ℝ :=
  ∑ h, if f h = x then p h else 0

theorem imageProb (f : H → X) {p : H → ℝ} (hp : Prob p) : Prob (imageLaw f p) := by
  constructor
  · intro x
    apply Finset.sum_nonneg
    intro h _
    split
    · exact hp.1 h
    · exact le_rfl
  · unfold imageLaw
    rw [Finset.sum_comm]
    simpa using hp.2

theorem full (f : H → X) (hi : Function.Injective f) (p : H → ℝ) (h : H) :
    imageLaw f p (f h) = p h := by
  classical
  simp [imageLaw, hi.eq_iff]

theorem posImage (f : H → X) {p : H → ℝ} (hp : ∀ h, 0 < p h) (h : H) :
    0 < imageLaw f p (f h) := by
  unfold imageLaw
  apply Finset.sum_pos'
  · intro i _
    split
    · exact (hp i).le
    · exact le_rfl
  · exact ⟨h, Finset.mem_univ _, by simpa using hp h⟩

def joint (p : H → ℝ) (q : M → ℝ) (z : H × M) := p z.1 * q z.2

theorem jointProb {p : H → ℝ} {q : M → ℝ} (hp : Prob p) (hq : Prob q) :
    Prob (joint p q) := by
  refine ⟨fun z => mul_nonneg (hp.1 z.1) (hq.1 z.2), ?_⟩
  rw [Fintype.sum_prod_type]
  simp [joint, ← Finset.mul_sum, hq.2, hp.2]

structure Test (H M X P : Type) [Fintype H] [Fintype M] where
  law : H → ℝ
  masks : M → ℝ
  lawProb : Prob law
  positive : ∀ h, 0 < law h
  masksProb : Prob masks
  see : P → H → X
  ballot : P → H × M → X
  pass : P → M → Bool
  witness : ∃ i, Function.Injective (see i)
  survives : ∀ i, 0 < ∑ m, if pass i m then masks m else 0
  readback : ∀ i h g m,
    ballot i (g,m) = see i h ↔ see i g = see i h ∧ pass i m = true
  weight : P → ℝ
  weightPos : ∀ i, 0 < weight i

variable (t : Test H M X P)

def provisional (i : P) :=
  imageLaw (t.ballot i) (joint t.law t.masks)

def success (i : P) := ∑ m, if t.pass i m then t.masks m else 0

theorem ratio (i : P) (h : H) :
    provisional t i (t.see i h) = imageLaw (t.see i) t.law (t.see i h) * success t i := by
  unfold provisional imageLaw success
  rw [Fintype.sum_prod_type, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro g _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro m _
  by_cases a : t.see i g = t.see i h <;> cases b : t.pass i m <;>
    simp [t.readback, a, b, joint]

theorem noFiber (f : H → X) (p : H → ℝ) (x : X) (no : ¬ ∃ h, f h = x) :
    imageLaw f p x = 0 := by
  unfold imageLaw
  exact Finset.sum_eq_zero (fun h _ => if_neg (fun e => no ⟨h,e⟩))

def data : Data (H → ℝ) P X where
  ok := Prob
  view p i := imageLaw (t.see i) p
  ref := provisional t
  w := t.weight
  pos := t.weightPos
  sep p q _ _ same := by
    obtain ⟨i,hi⟩ := t.witness
    funext h
    exact (full _ hi p h).symm.trans ((congrFun (same i) (t.see i h)).trans (full _ hi q h))
  ref_prob i := imageProb _ (jointProb t.lawProb t.masksProb)
  prob _ hp _ := imageProb _ hp
  out := t.law
  legal := t.lawProb
  supp p _ i x hx := by
    apply noFiber
    rintro ⟨h,rfl⟩
    exact (posImage _ t.positive h).ne' hx
  flat i := by
    have hpos : 0 < success t i := t.survives i
    refine ⟨(success t i)⁻¹, inv_pos.mpr hpos, ?_⟩
    intro x hx
    by_cases ex : ∃ h, t.see i h = x
    · obtain ⟨h,rfl⟩ := ex
      rw [ratio, mul_comm _ (success t i), inv_mul_cancel_left₀ hpos.ne']
    · exact (hx (noFiber _ _ x ex)).elim

def certifiedSpec := SharedCommand.spec (data t)

#print axioms certifiedSpec
end
end ReturnVote
