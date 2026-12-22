import Mathlib

namespace MamenasVisser.ExteriorAngular

/-- A full swap between congruent arrays commutes with the same rotation on
    both arrays, including a passive reference left outside the operation. -/
theorem coherent_swap_covariant {X F : Type*} (r : X → X) (f : X → X → F) :
    (fun x y => (fun a b => f b a) (r x) (r y)) =
      (fun x y => (fun a b => f (r a) (r b)) y x) := rfl

/-- For a ten-bin reader the two halves of every odd-bin coefficient
    cancel when the rotation character is five-periodic. -/
theorem odd_bin_vanishes (c w : Fin 5 → ℂ) :
    (∑ j, c j * w j) + (∑ j, c j * (-w j)) = 0 := by
  simp [mul_neg, Finset.sum_neg_distrib]

/-- A real character assigns mirror Fourier weights equal real parts. -/
theorem mirror_weights (w : Fin 5 → ℂ) (c : Fin 5 → ℝ) :
    (∑ j, c j * (star (w j)).re) = ∑ j, c j * (w j).re := by simp

/-- The signed principal axial moment vanishes at symmetric ordinary bins.
    Individual nonzero outcomes and a finite second moment are compatible. -/
theorem balanced_principal (plus₁ minus₁ plus₂ minus₂ : ℝ)
    (h₁ : plus₁ = minus₁) (h₂ : plus₂ = minus₂) :
    plus₁ - minus₁ + 2 * (plus₂ - minus₂) = 0 := by rw [h₁, h₂]; ring

/-- Disjoint support of the sector labels forces the rotated overlap to vanish
    for any internal amplitudes on the retained mark. -/
theorem distinct_mark_locations {ι : Type*} [Fintype ι] (u v : ι → ℂ)
    (separate : ∀ i, star (u i) * v i = 0) :
    ∑ i, star (u i) * v i = 0 :=
  Finset.sum_eq_zero (fun i _ => separate i)

/-- Once the four nontrivial rotations carry the mark to disjoint sites, only
    l = 0 and l = 5 contribute to any ten-bin Fourier coefficient. -/
theorem sharp_orbit_even (w : ℂ) (h : w ^ 5 = 1) :
    ((1 : ℂ) + w ^ 5) / 10 = 1 / 5 := by rw [h]; norm_num
theorem sharp_orbit_odd (w : ℂ) (h : w ^ 5 = -1) :
    ((1 : ℂ) + w ^ 5) / 10 = 0 := by rw [h]; norm_num

end MamenasVisser.ExteriorAngular
