import EventAlgebra.OperationalBornBridge

/-! A dense version of the record bridge. No trace or affine probability hypothesis.
One continuous extension on effects and simultaneous approximation of each pair by
disjoint events of the same finite test suffice. -/
set_option autoImplicit false
open Filter Topology Matrix
open scoped ComplexOrder

namespace EventAlgebra.DenseRecords

universe u v
variable {C : Type u} {Ω : C → Type v} [∀ c, Fintype (Ω c)] {d : ℕ}
abbrev Mat (k : ℕ) := Matrix (Fin k) (Fin k) ℂ

variable (W : CompleteRecordWeights C Ω) (R : CompleteRecordEffects d C Ω)

def DensePairs : Prop :=
  ∀ {E F : Mat d}, IsEffect E → IsEffect F → IsEffect (E + F) →
    ∃ (c : ℕ → C) (S T : ∀ n, Finset (Ω (c n))),
      (∀ n, Disjoint (S n) (T n)) ∧
      Tendsto (fun n => recordEventEffect R (c n) (S n)) atTop (𝓝 E) ∧
      Tendsto (fun n => recordEventEffect R (c n) (T n)) atTop (𝓝 F)

def Stable (v : Mat d → ℝ) : Prop :=
  ∀ {E : Mat d}, IsEffect E → ∀ (c : ℕ → C) (S : ∀ n, Finset (Ω (c n))),
    Tendsto (fun n => recordEventEffect R (c n) (S n)) atTop (𝓝 E) →
    Tendsto (fun n => recordEventWeight W (c n) (S n)) atTop (𝓝 (v E))

variable {v : Mat d → ℝ}

theorem single (h : DensePairs R) {E : Mat d} (hE : IsEffect E) :
    ∃ (c : ℕ → C) (S : ∀ n, Finset (Ω (c n))),
      Tendsto (fun n => recordEventEffect R (c n) (S n)) atTop (𝓝 E) := by
  obtain ⟨c, S, _, _, hS, _⟩ := h hE isEffect_zero (by simpa using hE)
  exact ⟨c, S, hS⟩

theorem exact_weight (hv : Stable W R v) (c : C) (S : Finset (Ω c)) :
    recordEventWeight W c S = v (recordEventEffect R c S) := by
  classical
  exact tendsto_nhds_unique tendsto_const_nhds
    (hv (recordEventEffect_isEffect R c S) (fun _ => c) (fun _ => S) tendsto_const_nhds)

theorem valuation (h : DensePairs R) (hv : Stable W R v) :
    IsEffectValuation v := by
  classical
  constructor
  · intro E hE
    obtain ⟨c, S, hS⟩ := single R h hE
    exact ge_of_tendsto (hv hE c S hS)
      (Eventually.of_forall fun n => recordEventWeight_nonneg W (c n) (S n))
  · intro E hE
    obtain ⟨c, S, hS⟩ := single R h hE
    exact le_of_tendsto (hv hE c S hS)
      (Eventually.of_forall fun n => recordEventWeight_le_one W (c n) (S n))
  · obtain ⟨c, _, _⟩ := single R h (isEffect_one (d := d))
    have eq := exact_weight W R hv (c 0) Finset.univ
    rw [recordEventWeight_univ, recordEventEffect_univ] at eq
    exact eq.symm
  · intro E F hE hF hEF
    obtain ⟨c, S, T, hdisj, hS, hT⟩ := h hE hF hEF
    have hu : Tendsto (fun n => recordEventEffect R (c n) (S n ∪ T n))
        atTop (𝓝 (E + F)) := by
      simp only [recordEventEffect_union R _ (hdisj _)]
      exact hS.add hT
    apply tendsto_nhds_unique (hv hEF c (fun n => S n ∪ T n) hu)
    simp only [recordEventWeight_union W _ (hdisj _)]
    exact (hv hE c S hS).add (hv hF c T hT)

theorem unique_record_born (h : DensePairs R) (hv : Stable W R v) :
    ∃! ρ : Mat d, IsState ρ ∧ ∀ (c : C) (S : Finset (Ω c)),
      recordEventWeight W c S = (bornWeight ρ (recordEventEffect R c S)).re := by
  classical
  obtain ⟨ρ, ⟨hρ, hrep⟩, huniq⟩ := finite_busch_gleason (valuation W R h hv)
  refine ⟨ρ, ⟨hρ, ?_⟩, ?_⟩
  · intro c S
    rw [exact_weight W R hv c S]
    exact hrep _ (recordEventEffect_isEffect R c S)
  · rintro σ ⟨hσ, hrecords⟩
    apply huniq σ
    refine ⟨hσ, ?_⟩
    intro E hE
    obtain ⟨c, S, hS⟩ := single R h hE
    have cont : Continuous (fun A : Mat d => (bornWeight σ A).re) := by
      unfold bornWeight
      fun_prop
    apply tendsto_nhds_unique (hv hE c S hS)
    simp only [hrecords]
    exact (cont.tendsto E).comp hS

#print axioms unique_record_born
end EventAlgebra.DenseRecords
