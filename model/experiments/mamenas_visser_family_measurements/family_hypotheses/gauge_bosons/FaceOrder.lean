import Mathlib.Tactic

namespace OPH.MamenasVisser.FaceOrder

/-- Two orders reach the dark interferometer port with amplitude one half
of their difference. A maximally mixed three-dimensional input averages
all three columns. -/
theorem dark_zero_iff {E : Type*} [NormedAddCommGroup E] (x y : E) :
    ‖x - y‖ ^ 2 / (12 : ℝ) = 0 ↔ x = y := by
  simp [sub_eq_zero]

theorem positive_dark_iff {E : Type*} [NormedAddCommGroup E] (x y : E) :
    0 < ‖x - y‖ ^ 2 / (12 : ℝ) ↔ x ≠ y := by
  constructor
  · rintro h rfl
    simp at h
  · intro h
    have hp : 0 < ‖x - y‖ := norm_pos_iff.mpr (sub_ne_zero.mpr h)
    positivity

/-- Stack the real and imaginary parts of all complex matrix entries.
Each unitary three-level arm has squared Frobenius norm three. -/
theorem trace_overlap {n : ℕ} (x y : Fin n → ℝ)
    (hx : ∑ i, x i ^ 2 = 3) (hy : ∑ i, y i ^ 2 = 3) :
    (∑ i, (x i - y i)^2)/12 = (1 - (∑ i, x i * y i)/3)/2 := by
  have h : ∀ i, (x i - y i)^2 = x i^2 + y i^2 - 2 * (x i * y i) := by
    intro i
    ring
  simp_rw [h]
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hx, hy]
  ring

theorem flat_triangle {G : Type*} [Group G] (a b c : G) :
    (a*c⁻¹) * (c*b⁻¹) * (b*a⁻¹) = 1 := by group

/-- Column-vector convention for the three successive directed links. -/
theorem rechart_triangle {G : Type*} [Group G] (a b c x y z : G) :
    (a*z*c⁻¹) * (c*y*b⁻¹) * (b*x*a⁻¹) = a*(z*y*x)*a⁻¹ := by group

theorem rechart_preserves_order {G : Type*} [Group G] (a x y : G) :
    (a*x*a⁻¹)*(a*y*a⁻¹) = (a*y*a⁻¹)*(a*x*a⁻¹) ↔ x*y = y*x := by
  constructor
  · intro h
    calc
      x*y = a⁻¹*((a*x*a⁻¹)*(a*y*a⁻¹))*a := by group
      _ = a⁻¹*((a*y*a⁻¹)*(a*x*a⁻¹))*a := by rw [h]
      _ = y*x := by group
  · intro h
    calc
      _ = a*(x*y)*a⁻¹ := by group
      _ = a*(y*x)*a⁻¹ := by rw [h]
      _ = _ := by group

end OPH.MamenasVisser.FaceOrder

