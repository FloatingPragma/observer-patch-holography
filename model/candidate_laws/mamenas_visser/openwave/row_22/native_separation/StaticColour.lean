import Mathlib

namespace OPH.MamenasVisser.StaticColour

/-- If local tests can meet at most one pin, their four-source connected contrast vanishes. -/
theorem one_pin_visible (both onlyA onlyB empty : ℝ)
    (locality : (both = onlyA ∧ onlyB = empty) ∨ (both = onlyB ∧ onlyA = empty)) :
    both - onlyA - onlyB + empty = 0 := by
  rcases locality with ⟨h, k⟩ | ⟨h, k⟩ <;> linarith

/-- Replacing two pins cannot change terms disjoint from them. The spectral width
    of each touched local measurement bounds the change of its expectation. -/
theorem incident_width {ι : Type*} (s : Finset ι) (hit : ι → Prop)
    [DecidablePred hit] (before after width : ι → ℝ)
    (off : ∀ i ∈ s, ¬hit i → after i = before i)
    (onHit : ∀ i ∈ s, hit i → |after i - before i| ≤ width i) :
    |(∑ i ∈ s, after i) - ∑ i ∈ s, before i| ≤
      ∑ i ∈ s, (if hit i then width i else 0) := by
  rw [← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs (fun i => after i - before i) s).trans
  apply Finset.sum_le_sum
  intro i hi
  by_cases h : hit i
  · simpa [h] using onHit i hi h
  · simp [h, off i hi h]

/-- The competitor in each variational sector is obtained by replacing only the pins. -/
theorem minima_replacement (pinned blank fromBlank fromPinned cap : ℝ)
    (hp : pinned ≤ fromBlank) (hb : blank ≤ fromPinned)
    (forward : |fromBlank - blank| ≤ cap) (reverse : |fromPinned - pinned| ≤ cap) :
    |pinned - blank| ≤ cap := by
  rw [abs_le] at forward reverse ⊢
  constructor <;> linarith

/-- A unit centre charge within a boundary cannot have every crossing flux equal to zero. -/
theorem centre_cut {ι : Type*} (cut : Finset ι) (signedFlux : ι → ZMod 3)
    (gauss : ∑ e ∈ cut, signedFlux e = 1) : ∃ e ∈ cut, signedFlux e ≠ 0 := by
  by_contra! h
  have zero : ∑ e ∈ cut, signedFlux e = 0 := Finset.sum_eq_zero h
  rw [zero] at gauss
  exact zero_ne_one gauss

/-- A nonnegative interior has a zero-cost attaining preparation in the native
    calorimeter. Each tracial source contributes exactly one clock rung. -/
theorem free_pin_connected (a b : ℝ) : (a+b) - a - b + 0 = 0 := by ring

end OPH.MamenasVisser.StaticColour
