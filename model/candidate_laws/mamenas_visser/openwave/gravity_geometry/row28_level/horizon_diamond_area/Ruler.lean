import Mathlib

/-! Finite implications of the independently sampled return times. -/

namespace OPH.OpenWave.DiamondRuler

/-- A common rescaling cancels in the triangle inequality. These ratios
refer to calibrated distances in the same tick units. -/
theorem relativeToleranceOfViolation
    (longLower otherUpper longDistance otherDistances ε : ℝ)
    (positive : 0 < longLower + otherUpper)
    (longBound : (1 - ε) * longLower ≤ longDistance)
    (otherBound : otherDistances ≤ (1 + ε) * otherUpper)
    (triangle : longDistance ≤ otherDistances) :
    (longLower - otherUpper) / (longLower + otherUpper) ≤ ε := by
  apply (div_le_iff₀ positive).mpr
  have joined := longBound.trans (triangle.trans otherBound)
  nlinarith

private theorem pathLengthLowerBound (legs : List ℝ)
    (paid : ∀ t ∈ legs, 1 ≤ t) : (legs.length : ℝ) ≤ legs.sum := by
  induction legs with
  | nil => simp
  | cons t rest ih =>
    have first := paid t (List.mem_cons_self)
    have tail := ih (fun leg present => paid leg (List.mem_cons_of_mem t present))
    simp only [List.length_cons, Nat.cast_add, Nat.cast_one, List.sum_cons]
    linarith

/-- If all booked contacts pay at least one tick and the direct contact
costs at least two, a path of two one-tick contacts realizes the shortest
distance. Further paths with the same per-contact bound preserve it. -/
theorem twoOneTickContacts (paths : Set (List ℝ))
    (twoLegs : [1, 1] ∈ paths) (nonempty : ∀ legs ∈ paths, 0 < legs.length)
    (direct : ∀ t, [t] ∈ paths → 2 ≤ t)
    (paid : ∀ legs ∈ paths, ∀ t ∈ legs, 1 ≤ t) :
    IsLeast (List.sum '' paths) 2 := by
  refine ⟨⟨[1, 1], twoLegs, by norm_num⟩, ?_⟩
  rintro _ ⟨legs, present, rfl⟩
  cases legs with
  | nil => simpa using nonempty [] present
  | cons t rest =>
    cases rest with
    | nil => simpa using direct t present
    | cons u tail =>
      apply le_trans _ (pathLengthLowerBound (t :: u :: tail) (paid _ present))
      norm_cast
      simp

end OPH.OpenWave.DiamondRuler
