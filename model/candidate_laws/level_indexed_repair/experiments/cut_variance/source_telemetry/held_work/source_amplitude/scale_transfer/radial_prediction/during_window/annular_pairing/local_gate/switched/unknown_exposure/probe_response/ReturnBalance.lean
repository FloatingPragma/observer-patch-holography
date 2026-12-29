import Mathlib.Tactic

namespace OPH.ProbeReturn

/-- Contributions of one, two, or three consecutive doors with zero mean.
    Cyclic permutations cover every initial hand. -/
theorem partial_turn (a b c B : ℝ) (closed : a + b + c = 0)
    (bound : 0 ≤ B) (ha : |a| ≤ B) (hc : |c| ≤ B) :
    |(0:ℝ)| ≤ B ∧ |a| ≤ B ∧ |a+b| ≤ B ∧ |a+b+c| ≤ B := by
  have h : a+b = -c := by linarith
  simpa [h, closed] using
    (show 0 ≤ B ∧ |a| ≤ B ∧ |c| ≤ B ∧ 0 ≤ B from ⟨bound, ha, hc, bound⟩)

/-- Telescoping the changes of potential on all paths leaves only each
    station's partial-turn discrepancy. -/
theorem full_turn_bound {ι : Type*} (s : Finset ι) (e cap : ι → ℝ)
    (n rate returned : ℝ)
    (book : returned - n*rate = ∑ h ∈ s, e h)
    (localBound : ∀ h ∈ s, |e h| ≤ cap h) :
    |returned - n*rate| ≤ ∑ h ∈ s, cap h := by
  rw [book]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum localBound)

end OPH.ProbeReturn
