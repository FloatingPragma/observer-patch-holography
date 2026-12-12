import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith

namespace ReciprocalSeam.TwoExits

variable {W : Type} [AddCommGroup W]

/-- One real circulation coordinate. Remaining records can be vector-valued. -/
def bounded (f : ℝ → W) : Prop :=
  ∃ s : Finset ℝ, ∀ x, f x ≠ 0 → x ∈ s

def dark (a : ℝ) (f : ℝ → W) (x : ℝ) := f (x-a) - f x

theorem finite_dark (f : ℝ → W) (hf : bounded f) (a : ℝ) :
    bounded (dark a f) := by
  classical
  obtain ⟨s, hs⟩ := hf
  refine ⟨s ∪ s.image (· + a), ?_⟩
  intro x hx
  by_cases h : f x = 0
  · have prev : f (x-a) ≠ 0 := by
      intro he
      apply hx
      simp [dark, he, h]
    exact Finset.mem_union_right _ (Finset.mem_image.mpr ⟨x-a, hs _ prev, sub_add_cancel _ _⟩)
  · exact Finset.mem_union_left _ (hs x h)

theorem zero_dark (f : ℝ → W) (hf : bounded f) (nonzero : f ≠ 0) (a : ℝ) :
    dark a f = 0 ↔ a = 0 := by
  classical
  constructor
  · intro h
    obtain ⟨s, hs⟩ := hf
    let t := s.filter fun x => f x ≠ 0
    have tm (x : ℝ) : x ∈ t ↔ f x ≠ 0 :=
      ⟨fun hx => (Finset.mem_filter.mp hx).2,
       fun hx => Finset.mem_filter.mpr ⟨hs x hx, hx⟩⟩
    have ht : t.Nonempty := by
      by_contra empty
      apply nonzero
      funext x
      by_contra hx
      exact empty ⟨x,(tm x).mpr hx⟩
    let m := t.max' ht
    have hm := (tm m).mp (t.max'_mem ht)
    have fixed (x : ℝ) : f (x-a) = f x := sub_eq_zero.mp (congrFun h x)
    have lo : m-a ≤ m := t.le_max' _ ((tm _).mpr (by rw [fixed]; exact hm))
    have hi : m+a ≤ m := t.le_max' _ ((tm _).mpr (by
      rw [← fixed (m+a), add_sub_cancel_right]
      exact hm))
    linarith
  · rintro rfl
    funext x
    simp [dark]

theorem two_dark (f : ℝ → W) (hf : bounded f) (nonzero : f ≠ 0) (u l : ℝ) :
    dark l (dark u f) = 0 ↔ u = 0 ∨ l = 0 := by
  by_cases hu : u = 0
  · rw [(zero_dark f hf nonzero u).mpr hu]
    simp [hu, dark, funext_iff]
  · have h : dark u f ≠ 0 := mt (zero_dark f hf nonzero u).mp hu
    rw [zero_dark _ (finite_dark f hf u) h l]
    simp [hu]

/-- The first dark exit must occur on some product. The second dark exit
    is forbidden on that branch. No individual product label is prescribed. -/
theorem whole (f : ℝ → W) (hf : bounded f) (nonzero : f ≠ 0) (u l d : ℝ)
    (conserve : d = u+l)
    (single : dark u f ≠ 0 ∨ dark l f ≠ 0)
    (pair : dark l (dark u f) = 0) :
    d ≠ 0 ∧ ((u = 0 ∧ l = d) ∨ (l = 0 ∧ u = d)) := by
  have one := (two_dark f hf nonzero u l).mp pair
  simp only [ne_eq, zero_dark f hf nonzero] at single
  rcases one with a | b
  · have h : l ≠ 0 := single.resolve_left (not_not.mpr a)
    exact ⟨by intro; apply h; linarith, Or.inl ⟨a, by linarith⟩⟩
  · have h : u ≠ 0 := single.resolve_right (not_not.mpr b)
    exact ⟨by intro; apply h; linarith, Or.inr ⟨b, by linarith⟩⟩

end ReciprocalSeam.TwoExits

#print axioms ReciprocalSeam.TwoExits.two_dark
#print axioms ReciprocalSeam.TwoExits.whole
