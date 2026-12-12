import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! The observer compares the same seven references once against each
product. Repeated readings retain their multiplicity. No colour response
or sign of a product is specified. -/

namespace ReciprocalSeam.CatalogueEcho

noncomputable def menu (u l d c₁ c₂ c₃ : ℝ) : List ℝ :=
  let R := [0, d, u, l, c₁, c₂, c₃]
  R.map (· - u) ++ R.map (· - l)

/-- A difference is reversible here when both signs occur in the menu. -/
def Reversible (A : List ℝ) (x : ℝ) : Prop := x ∈ A ∧ -x ∈ A

/-- The vacancy, parent and two products supply these pairs for any
values of the three additional references. -/
theorem signed_differences (u l d c₁ c₂ c₃ : ℝ) (additive : d = u + l) :
    Reversible (menu u l d c₁ c₂ c₃) u ∧
    Reversible (menu u l d c₁ c₂ c₃) l ∧
    Reversible (menu u l d c₁ c₂ c₃) (u - l) := by
  have left (r : ℝ) (hr : r ∈ [0, d, u, l, c₁, c₂, c₃]) :
      r - u ∈ menu u l d c₁ c₂ c₃ :=
    List.mem_append.mpr (Or.inl (List.mem_map.mpr ⟨r, hr, rfl⟩))
  have right (r : ℝ) (hr : r ∈ [0, d, u, l, c₁, c₂, c₃]) :
      r - l ∈ menu u l d c₁ c₂ c₃ :=
    List.mem_append.mpr (Or.inr (List.mem_map.mpr ⟨r, hr, rfl⟩))
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨right u (by simp), ?_⟩⟩
  · simpa only [additive, add_sub_cancel_right] using right d (by simp)
  · simpa only [zero_sub] using left 0 (by simp)
  · simpa only [additive, add_sub_cancel_left] using left d (by simp)
  · simpa only [zero_sub] using right 0 (by simp)
  · rw [neg_sub]
    exact left l (by simp)

/-- If the two products coincide, their menus are identical copies and
every reading occurs an even number of times. -/
theorem distinct_of_odd_count (u l d c₁ c₂ c₃ : ℝ)
    (odd_count : ∃ x : ℝ, Odd ((menu u l d c₁ c₂ c₃).count x)) : u ≠ l := by
  intro same
  subst l
  obtain ⟨x, n, hn⟩ := odd_count
  unfold menu at hn
  dsimp only at hn
  rw [List.count_append] at hn
  omega

/-- One odd multiplicity and at most one reversible nonzero magnitude
force one product to be neutral and the other to carry the entire parent.
The parent is necessarily nonzero. -/
theorem whole_from_menu (u l d c₁ c₂ c₃ : ℝ) (additive : d = u + l)
    (odd_count : ∃ x : ℝ, Odd ((menu u l d c₁ c₂ c₃).count x))
    (unique_pair : ∀ x y : ℝ, x ≠ 0 → y ≠ 0 →
      Reversible (menu u l d c₁ c₂ c₃) x →
      Reversible (menu u l d c₁ c₂ c₃) y → x = y ∨ x = -y) :
    d ≠ 0 ∧ ((u = 0 ∧ l = d) ∨ (l = 0 ∧ u = d)) := by
  have distinct := distinct_of_odd_count u l d c₁ c₂ c₃ odd_count
  obtain ⟨hu, hl, gap⟩ := signed_differences u l d c₁ c₂ c₃ additive
  by_cases uz : u = 0
  · exact ⟨by intro dz; apply distinct; linarith, Or.inl ⟨uz, by linarith⟩⟩
  by_cases lz : l = 0
  · exact ⟨by intro dz; apply distinct; linarith, Or.inr ⟨lz, by linarith⟩⟩
  have opposite := (unique_pair u l uz lz hu hl).resolve_left distinct
  exfalso
  apply uz
  rcases unique_pair u (u - l) uz (sub_ne_zero.mpr distinct) hu gap with h | h <;>
    linarith

/-- Removing one sign of a nonzero reversible reading loses no absolute
value. If forgetting all signs loses just one distinct reading, absolute
value is then injective on everything left. -/
theorem pair_of_one_loss (A : List ℝ)
    (loss : A.toFinset.card = (A.toFinset.image abs).card + 1)
    (x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0)
    (rx : Reversible A x) (ry : Reversible A y) : x = y ∨ x = -y := by
  have keep : A.toFinset.image abs ⊆ (A.toFinset.erase x).image abs := by
    intro a ha
    obtain ⟨z, hz, rfl⟩ := Finset.mem_image.mp ha
    by_cases h : z = x
    · subst z
      exact Finset.mem_image.mpr ⟨-x,
        Finset.mem_erase.mpr ⟨by intro eq; apply hx; linarith, List.mem_toFinset.mpr rx.2⟩,
        abs_neg x⟩
    · exact Finset.mem_image.mpr ⟨z, Finset.mem_erase.mpr ⟨h, hz⟩, rfl⟩
  have inj : Set.InjOn abs (↑(A.toFinset.erase x) : Set ℝ) := by
    apply Finset.card_image_iff.mp
    apply le_antisymm Finset.card_image_le
    rw [Finset.card_erase_of_mem (List.mem_toFinset.mpr rx.1), loss]
    exact Finset.card_le_card keep
  by_cases eq : x = y
  · exact Or.inl eq
  right
  by_contra neg
  have same : y = -y := inj
    (Finset.mem_erase.mpr ⟨Ne.symm eq, List.mem_toFinset.mpr ry.1⟩)
    (Finset.mem_erase.mpr ⟨Ne.symm neg, List.mem_toFinset.mpr ry.2⟩)
    (abs_neg y).symm
  apply hy
  linarith

/-- Directly in terms of the two panel counts. -/
theorem whole_from_counts (u l d c₁ c₂ c₃ : ℝ) (additive : d = u + l)
    (odd_count : ∃ x : ℝ, Odd ((menu u l d c₁ c₂ c₃).count x))
    (loss : (menu u l d c₁ c₂ c₃).toFinset.card =
      ((menu u l d c₁ c₂ c₃).toFinset.image abs).card + 1) :
    d ≠ 0 ∧ ((u = 0 ∧ l = d) ∨ (l = 0 ∧ u = d)) :=
  whole_from_menu u l d c₁ c₂ c₃ additive odd_count (pair_of_one_loss _ loss)

end ReciprocalSeam.CatalogueEcho

#print axioms ReciprocalSeam.CatalogueEcho.signed_differences
#print axioms ReciprocalSeam.CatalogueEcho.distinct_of_odd_count
#print axioms ReciprocalSeam.CatalogueEcho.whole_from_menu
#print axioms ReciprocalSeam.CatalogueEcho.pair_of_one_loss
#print axioms ReciprocalSeam.CatalogueEcho.whole_from_counts
