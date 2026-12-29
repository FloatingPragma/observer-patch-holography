import Mathlib

/-! Three resolved regions. For equal negative thirds in a calibrated
relative electric phase experiment the nontrivial cube roots each give
dark probability 3/4 at unit visibility. -/
namespace OPH.SplitCatch

def occupancy (a b c : Fin 4) : Nat :=
  if a=3 ∨ b=3 ∨ c=3 then 0 else if a=0 then 1 else if b=0 then 2
  else if c=0 then 3 else 4

def active (a b c j : Fin 4) : Bool :=
  match j.val with
  | 0 => a.val % 3 != 0
  | 1 => b.val % 3 != 0
  | 2 => c.val % 3 != 0
  | _ => a.val % 3 != b.val % 3

/-- Class 0 marks co-location, 1/2/3 the empty bin, 4 the fully split case. -/
theorem four_profiles : ∀ a b c j : Fin 4, a.val + b.val + c.val = 3 →
    active a b c j = decide (occupancy a b c ≠ 0 ∧ occupancy a b c ≠ j.val+1) := by
  decide +kernel

theorem two_nulls : ∀ a b c : Fin 4, a.val + b.val + c.val = 3 →
    ((active a b c 0 = false ∧ active a b c 1 = false) ↔ occupancy a b c = 0) := by
  decide +kernel

theorem recover {s : ℝ} {w d : Fin 4 → ℝ}
    (total : s = ∑ i, w i) (response : ∀ i, 4*d i=3*(s-w i)) :
    s=(4/9)*∑ i, d i ∧ ∀ i, w i=s-(4/3)*d i := by
  have h₀ := response 0
  have h₁ := response 1
  have h₂ := response 2
  have h₃ := response 3
  rw [Fin.sum_univ_four] at total
  constructor
  · rw [Fin.sum_univ_four]; linarith
  · intro i; linarith [response i]

theorem split_error {d m : Fin 4 → ℝ} {ε : ℝ} (h : ∀ i, |m i - d i| ≤ ε) :
    |(4/9)*(∑ i, m i) - (4/9)*(∑ i, d i)| ≤ (16/9)*ε := by
  obtain ⟨a₀,b₀⟩ := abs_le.mp (h 0)
  obtain ⟨a₁,b₁⟩ := abs_le.mp (h 1)
  obtain ⟨a₂,b₂⟩ := abs_le.mp (h 2)
  obtain ⟨a₃,b₃⟩ := abs_le.mp (h 3)
  simp only [Fin.sum_univ_four]
  apply abs_le.mpr
  constructor <;> linarith

end OPH.SplitCatch
