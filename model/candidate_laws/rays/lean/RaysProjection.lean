import ObserverPatchHolography.CoreAxioms
import InformationProjection.GlobalObjective

/-!
A test of A3 on finite records. The feasibility, local support, separation
and likelihood ratios are inputs. Neither optimality nor uniqueness is an input.
-/
namespace SharedCommand
open OPH.Thermodynamics OPH.InformationProjection OPH.CoreAxioms
noncomputable section

variable {X S P : Type} [Fintype X] [Fintype P] [DecidableEq P]

def Prob (p : X → ℝ) : Prop := (∀ x, 0 ≤ p x) ∧ ∑ x, p x = 1

theorem shift (q p r : X → ℝ) (c : ℝ) (hq : Prob q)
    (hc : 0 < c) (hs : ∀ x, p x = 0 → q x = 0)
    (hr : ∀ x, p x ≠ 0 → p x = c * r x) :
    kl q r = kl q p + Real.log c := by
  have step (x : X) : klTerm (q x) (r x) =
      klTerm (q x) (p x) + q x * Real.log c := by
    by_cases h : q x = 0
    · simp [h]
    have h' : p x ≠ 0 := mt (hs x) h
    have hr' : r x ≠ 0 := by
      intro e
      apply h'
      rw [hr x h', e, mul_zero]
    have ratio : q x / r x = (q x / p x) * c := by
      rw [hr x h']
      field_simp
    rw [klTerm_of_pos h, klTerm_of_pos h, ratio,
        Real.log_mul (div_ne_zero h h') hc.ne', mul_add]
  unfold kl
  simp_rw [step]
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, hq.2, one_mul]

structure Data (S P X : Type) [Fintype X] where
  ok : S → Prop
  view : S → P → X → ℝ
  ref : P → X → ℝ
  w : P → ℝ
  pos : ∀ i, 0 < w i
  sep : ∀ s t, ok s → ok t → (∀ i, view s i = view t i) → s = t
  ref_prob : ∀ i, Prob (ref i)
  prob : ∀ s, ok s → ∀ i, Prob (view s i)
  out : S
  legal : ok out
  supp : ∀ s, ok s → ∀ i x, view out i x = 0 → view s i x = 0
  flat : ∀ i, ∃ c : ℝ, 0 < c ∧ ∀ x, view out i x ≠ 0 → view out i x = c * ref i x

variable (d : Data S P X)
def cost (s : S) := ∑ i, d.w i * kl (d.view s i) (d.ref i)

theorem gap (s : S) (h : d.ok s) (i : P) :
    kl (d.view s i) (d.ref i) =
      kl (d.view s i) (d.view d.out i) + kl (d.view d.out i) (d.ref i) := by
  classical
  obtain ⟨c,hc,hc'⟩ := d.flat i
  have p := d.prob d.out d.legal i
  rw [shift _ _ _ c (d.prob s h i) hc (d.supp s h i) hc',
      shift _ _ _ c p hc (d.supp d.out d.legal i) hc', kl_self, zero_add]

theorem strict (s : S) (h : d.ok s) (ne : s ≠ d.out) :
    cost d d.out < cost d s := by
  classical
  have eqs (i : P) := (d.prob s h i).2.trans (d.prob d.out d.legal i).2.symm
  apply Finset.sum_lt_sum
  · intro i _
    apply mul_le_mul_of_nonneg_left _ (d.pos i).le
    rw [gap d s h i]
    exact le_add_of_nonneg_left (kl_nonneg _ _ (d.prob s h i).1
      (d.prob d.out d.legal i).1 (d.supp s h i) (eqs i))
  · obtain ⟨i,hi⟩ := not_forall.mp (mt (d.sep s d.out h d.legal) ne)
    refine ⟨i, Finset.mem_univ _, mul_lt_mul_of_pos_left ?_ (d.pos i)⟩
    rw [gap d s h i]
    exact lt_add_of_pos_left _ (kl_pos_of_ne _ _ (d.prob s h i).1
      (d.prob d.out d.legal i).1 (d.supp s h i) (eqs i) hi)

def spec : InfoProjectionSpec S (X → ℝ) P where
  feasible := d.ok
  restrict := d.view
  reference := d.ref
  cover := Finset.univ
  cover_state_determining s t hs ht he := d.sep s t hs ht (fun i => he i (Finset.mem_univ _))
  weight := d.w
  weight_positive i _ := d.pos i
  localDivergence := kl
  divergence := cost d
  divergence_is_weighted _ := rfl
  realized := d.out
  realized_feasible := d.legal
  realized_minimal s h := by
    by_cases he : s = d.out
    · exact le_of_eq (congrArg (cost d) he.symm)
    · exact (strict d s h he).le
  realized_unique s h eq := by
    by_contra ne
    exact (strict d s h ne).ne eq.symm

#print axioms spec
end
end SharedCommand
