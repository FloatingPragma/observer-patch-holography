import Mathlib

namespace MamenasVisser.RetainedExterior

variable {ι κ η : Type*}

/-- The third index can purify all other hosts, even when they are entangled. -/
def prepared (v : ι → ℂ) (h : κ → η → ℂ) : Sum ι κ → Sum ι κ → η → ℂ
  | .inl i, .inr j, t => v i * h j t
  | _, _, _ => 0

noncomputable def crossSign {α : Type*} (s : ℂ) (ψ : α → α → η → ℂ) (a b : α) (t : η) : ℂ :=
  (ψ a b t + s * ψ b a t) / 2

theorem stay (s : ℂ) (v : ι → ℂ) (h : κ → η → ℂ) (i : ι) (j : κ) (t : η) :
    crossSign s (prepared v h) (.inl i) (.inr j) t = (v i * h j t) / 2 := by
  simp [crossSign, prepared]

theorem move (s : ℂ) (v : ι → ℂ) (h : κ → η → ℂ) (i : ι) (j : κ) (t : η) :
    crossSign s (prepared v h) (.inr j) (.inl i) t = s * (v i * h j t) / 2 := by
  simp [crossSign, prepared]

/-- The complement of the recorded marker has the same complete density entries
for every normalized marked ket, conditional on a factored history. -/
theorem exterior_entry [Fintype ι] (u : ι → ℂ) (h : κ → η → ℂ)
    (unit : ∑ i, u i * star (u i) = 1) (j k : κ) (t r : η) :
    ∑ i, (u i * h j t) * star (u i * h k r) = h j t * star (h k r) := by
  calc
    _ = ∑ i, (u i * star (u i)) * (h j t * star (h k r)) := by
      apply Finset.sum_congr rfl
      intro i _
      rw [star_mul]
      ring
    _ = _ := by rw [← Finset.sum_mul, unit, one_mul]

end MamenasVisser.RetainedExterior
