import Mathlib.Tactic

namespace RimSource

/-- At most two of the three door steps remain after complete turns cancel.
The sum of two steps has precisely the magnitude of the missing one. -/
theorem door_remainder {a b c d : ℝ} (turn : a + b + c = 0)
    (ha : |a| ≤ d) (hb : |b| ≤ d) (hc : |c| ≤ d) :
    |a + b| ≤ d ∧ |b + c| ≤ d ∧ |c + a| ≤ d := by
  have h₁ : a + b = -c := by linarith
  have h₂ : b + c = -a := by linarith
  have h₃ : c + a = -b := by linarith
  simpa [h₁, h₂, h₃, abs_neg] using And.intro hc (And.intro ha hb)

/-- The observed excess of exits over the potential of admissions is the
sum of the uncancelled steps, one bounded remainder at each interior home. -/
theorem exit_discrepancy {ι : Type*} (homes : Finset ι) (r d : ι → ℝ)
    (exits source : ℝ) (balance : exits - source = ∑ i ∈ homes, r i)
    (bounded : ∀ i ∈ homes, |r i| ≤ d i) :
    |exits - source| ≤ ∑ i ∈ homes, d i := by
  rw [balance]
  exact (Finset.abs_sum_le_sum_abs r homes).trans (Finset.sum_le_sum bounded)

/-- Under the declared two-home support and known total dose, one local exit
count gives a two-sided certificate for the amount issued at the second home. -/
theorem dose_interval {observed n second p q d : ℝ} (gain : 0 < q - p)
    (reading : |observed - ((n - second)*p + second*q)| ≤ d) :
    (observed - n*p - d)/(q-p) ≤ second ∧
      second ≤ (observed - n*p + d)/(q-p) := by
  obtain ⟨lo, hi⟩ := abs_le.mp reading
  constructor
  · apply (div_le_iff₀ gain).2
    linarith
  · apply (le_div_iff₀ gain).2
    linarith

end RimSource
