import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! A separate parent–vacancy reading fixes the scale and orientation.
Only the observed support and one odd multiplicity are required from
the signed exchange panel. The product readings need not be assumed
additive. Extra reference readings are arbitrary. -/

namespace ReciprocalSeam.CatalogueEcho.Parent

noncomputable def panel (R : List ℝ) (u v : ℝ) : List ℝ :=
  R.map (· - u) ++ R.map (· - v)

/-- All readings lie in the observed five-value set, in common scale s. -/
def allowed (s z : ℝ) : Prop :=
  z = -3 * s ∨ z = 0 ∨ z = s ∨ z = 3 * s ∨ z = 4 * s

/-- Both the empty and the parent references have been compared with x. -/
theorem candidates (s x : ℝ) (scale : s ≠ 0)
    (empty : allowed s (-x)) (parent : allowed s (-3 * s - x)) :
    x = 0 ∨ x = -3 * s ∨ x = -4 * s := by
  rcases empty with e | e | e | e | e
  · exfalso
    apply scale
    rcases parent with h | h | h | h | h <;> linarith
  · exact Or.inl (by linarith)
  · exfalso
    apply scale
    rcases parent with h | h | h | h | h <;> linarith
  · exact Or.inr (Or.inl (by linarith))
  · exact Or.inr (Or.inr (by linarith))

/-- The only nonzero reversible magnitude in the observed support. -/
theorem signed_gap (s z : ℝ) (nz : z ≠ 0)
    (forward : allowed s z) (reverse : allowed s (-z)) :
    z = -3 * s ∨ z = 3 * s := by
  rcases forward with h | h | h | h | h
  · exact Or.inl h
  · exact (nz h).elim
  · exfalso
    apply nz
    rcases reverse with r | r | r | r | r <;> linarith
  · exact Or.inr h
  · exfalso
    apply nz
    rcases reverse with r | r | r | r | r <;> linarith

/-- The menu can have any number of additional references. It must use
the same list for both products and include the four named readings. -/
theorem whole_of_parent (s d u v : ℝ) (R : List ℝ)
    (scale : s ≠ 0) (calibration : d = -3 * s)
    (vacant : 0 ∈ R) (double : d ∈ R) (first : u ∈ R) (second : v ∈ R)
    (odd_count : ∃ x : ℝ, Odd ((panel R u v).count x))
    (support : ∀ z ∈ panel R u v, allowed s z) :
    d ≠ 0 ∧ ((u = 0 ∧ v = d) ∨ (u = d ∧ v = 0)) := by
  subst d
  have distinct : u ≠ v := by
    intro same
    subst v
    obtain ⟨x, n, hn⟩ := odd_count
    rw [panel, List.count_append] at hn
    omega
  have left (r : ℝ) (hr : r ∈ R) : allowed s (r - u) :=
    support _ (List.mem_append.mpr (Or.inl (List.mem_map.mpr ⟨r, hr, rfl⟩)))
  have right (r : ℝ) (hr : r ∈ R) : allowed s (r - v) :=
    support _ (List.mem_append.mpr (Or.inr (List.mem_map.mpr ⟨r, hr, rfl⟩)))
  have gap := signed_gap s (u - v) (sub_ne_zero.mpr distinct)
    (right u first) (by rw [neg_sub]; exact left v second)
  have hu := candidates s u scale (by simpa only [zero_sub] using left 0 vacant)
    (left _ double)
  have hv := candidates s v scale (by simpa only [zero_sub] using right 0 vacant)
    (right _ double)
  refine ⟨by intro h; apply scale; linarith, ?_⟩
  rcases hu with a | a | a <;> rcases hv with b | b | b
  all_goals first
    | exact Or.inl ⟨a, b⟩
    | exact Or.inr ⟨a, b⟩
    | exfalso; apply scale; rcases gap with g | g <;> linarith

/-- The fourteen observed comparisons in raw units, with an independently
calibrated parent reading of −3. No restriction on the three other
references is needed beyond the observed panel support. -/
theorem whole_raw (d u v c₁ c₂ c₃ : ℝ) (calibration : d = -3)
    (odd_count : ∃ x : ℝ, Odd ((panel [0, d, u, v, c₁, c₂, c₃] u v).count x))
    (support : ∀ z ∈ panel [0, d, u, v, c₁, c₂, c₃] u v,
      z = -3 ∨ z = 0 ∨ z = 1 ∨ z = 3 ∨ z = 4) :
    d ≠ 0 ∧ ((u = 0 ∧ v = d) ∨ (u = d ∧ v = 0)) := by
  apply whole_of_parent 1 d u v [0, d, u, v, c₁, c₂, c₃] one_ne_zero
    (by simpa using calibration) (by simp) (by simp) (by simp) (by simp) odd_count
  simpa only [allowed, mul_one] using support

end ReciprocalSeam.CatalogueEcho.Parent

#print axioms ReciprocalSeam.CatalogueEcho.Parent.candidates
#print axioms ReciprocalSeam.CatalogueEcho.Parent.signed_gap
#print axioms ReciprocalSeam.CatalogueEcho.Parent.whole_of_parent
#print axioms ReciprocalSeam.CatalogueEcho.Parent.whole_raw
