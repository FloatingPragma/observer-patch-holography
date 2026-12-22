import DiscreteCoulombGreen

namespace OPH.MamenasVisser.ReturnRod

open OPH.DiscreteCoulombGreen

/-- From the local Green equations of a connected finite network, construct
the clock's one-way first-passage solution away from an absorbing receiver.
The return experiment separately supplies the one-step meter and uniqueness. -/
theorem grounded_column {ι : Type*} [Fintype ι] [DecidableEq ι]
    (L G : Matrix ι ι ℚ) (N d : ℚ) (hN : N ≠ 0)
    (constant : ∀ x, ∑ z, L x z = 0)
    (poisson : ∀ x y, ∑ z, L x z * G z y =
      (if x = y then 1 else 0) - 1 / N)
    (x y : ι) (off : x ≠ y) :
    ∑ z, L x z * (2*d*N*(G y y-G z y)) = 2*d := by
  calc
    _ = (2*d*N*G y y) * (∑ z, L x z) -
        (2*d*N) * (∑ z, L x z * G z y) := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro z _
      ring
    _ = _ := by
      rw [constant x, poisson x y, if_neg off]
      field_simp
      ring

/-- For a symmetric measured walk, half the two stopping times is the
unit-current response multiplied by home degree and number of ports. -/
theorem half_commute (N d Gss Gyy Gsy Gys : ℚ) (symm : Gsy = Gys) :
    (2*d*N*(Gyy-Gsy) + 2*d*N*(Gss-Gys))/2 =
      d*N*(Gss+Gyy-2*Gsy) := by rw [symm]; ring

/-- One-way time on the finite native cell, in incident offers at home. -/
def cellHit (target atPort : Fin 12) : ℚ :=
  120 * (greenMatrix target target - greenMatrix atPort target)

theorem cell_absorbs (target : Fin 12) : cellHit target target = 0 := by
  simp [cellHit]

/-- Apply the OPH Poisson identity on the committed seam table.
10 is twice the calibrated home degree. -/
theorem cell_first_step : ∀ x y : Fin 12, x ≠ y →
    (∑ z, laplacianMatrix x z * cellHit y z) = 10 := by
  have zr : ∀ x : Fin 12, (∑ z : Fin 12, laplacianEntriesZ x z) = 0 := by decide
  have rows (x : Fin 12) : (∑ z, laplacianMatrix x z) = 0 := by
    simp only [laplacianMatrix_eq_cast]
    rw [← Int.cast_sum, zr x, Int.cast_zero]
  have rhs (x y : Fin 12) : ∑ z, laplacianMatrix x z * greenMatrix z y =
      (if x = y then 1 else 0) - 1/12 := by
    rw [← Matrix.mul_apply, laplacian_mul_green]
    by_cases h : x = y <;> simp [h, Matrix.sub_apply, allOnesQ]
  intro x y h
  have hh := grounded_column laplacianMatrix greenMatrix 12 5 (by norm_num) rows rhs x y h
  norm_num [cellHit] at hh ⊢
  exact hh

/-- The diagonal of the cell's Green function is constant. -/
def shellRod (r : Fin 4) : ℚ :=
  120 * (greenDistanceValue 0 - greenDistanceValue r)

theorem cell_radii :
    shellRod 1 = 22 ∧ shellRod 2 = 28 ∧ shellRod 3 = 30 := by
  obtain ⟨h₀, h₁, h₂, h₃⟩ := greenDistanceValue_display
  norm_num [shellRod,h₀,h₁,h₂,h₃]

theorem timed_held_residual :
    greenDistanceValue 3 - (greenDistanceValue 2 +
      (greenDistanceValue 1 - greenDistanceValue 2) *
      ((1/shellRod 3-1/shellRod 2)/(1/shellRod 1-1/shellRod 2))) = -1/225 := by
  obtain ⟨r₁,r₂,r₃⟩ := cell_radii
  obtain ⟨_, h₁, h₂, h₃⟩ := greenDistanceValue_display
  norm_num [r₁,r₂,r₃,h₁,h₂,h₃]

end OPH.MamenasVisser.ReturnRod
