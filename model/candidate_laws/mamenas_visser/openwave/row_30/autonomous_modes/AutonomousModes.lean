import Mathlib
import OPHScreen.ClockedMatterWaveRecords

open scoped BigOperators RealInnerProductSpace

namespace OPH.MamenasVisser.AutonomousModes

/-- At any excited port omitted by the receiver, the two propagated
orthogonal inputs have zero overlap, so the entire response vanishes. -/
theorem missed_excitation {V : Type*} [Fintype V] [DecidableEq V]
    (src receiver : Finset V) (factors : V → ℂ)
    (orth : ∀ x ∈ src, x ∉ receiver → factors x = 0)
    (miss : ¬src ⊆ receiver) : ∏ x, factors x = 0 := by
  classical
  obtain ⟨x,hs,hx⟩ := Finset.not_subset.mp miss
  exact Finset.prod_eq_zero (Finset.mem_univ x) (orth x hs hx)

/-- Distinct footprints of equal cardinality cannot read each other's transition. -/
theorem equal_order_diagonal {V I : Type*} [DecidableEq V]
    (sites : I → Finset V) (unique : Function.Injective sites) (r : ℕ)
    (size : ∀ j, (sites j).card = r) (K : I → I → ℂ)
    (locality : ∀ i j, ¬sites j ⊆ sites i → K i j = 0)
    (i j : I) (neq : i ≠ j) : K i j = 0 := by
  apply locality
  intro sub
  have same : sites j = sites i := Finset.eq_of_subset_of_card_le sub (by rw [size, size])
  exact neq (unique same).symm

/-- A source winding and the matched physical detector cancel on a diagonal
transition kernel, independently of the time evolution at each address. -/
theorem exact_winding_return {I : Type*} [Fintype I] [DecidableEq I]
    (phase Kdiag : I → ℂ) (K : I → I → ℂ)
    (unit : ∀ i, star (phase i) * phase i = 1)
    (diagonal : ∀ i j, K i j = if i=j then Kdiag i else 0) :
    (∑ i, ∑ j, star (phase i) * K i j * phase j) = ∑ i, Kdiag i := by
  classical
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_eq_single i]
  · rw [diagonal, if_pos rfl]
    calc
      _ = (star (phase i) * phase i) * Kdiag i := by ring
      _ = _ := by rw [unit, one_mul]
  · intro j _ hij
    rw [diagonal, if_neg (Ne.symm hij), mul_zero, zero_mul]
  · simp

/-- Gateways form one orthogonal projection E. Forward cell averaging has
real matrix F. The full returning word between gateway cuts is a Gram matrix. -/
theorem gateway_gram {I : Type*} [Fintype I] [DecidableEq I]
    (E F : Matrix I I ℝ) (herm : E.transpose=E) (idem : E*E=E) :
    (E*F*E).transpose*(E*F*E) = E*F.transpose*E*F*E := by
  simp only [Matrix.transpose_mul, herm]
  simp only [Matrix.mul_assoc] at *
  rw [← Matrix.mul_assoc E E, idem]

/-- The positive complete-instrument response at two periods is a norm square.
Cauchy–Schwarz bounds the undamped, single-frequency recurrence residual. -/
theorem retained_recurrence_bound {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {x y : V} (unit : inner ℝ x x = 1) :
    1 - (inner ℝ x y)^2 ≤ inner ℝ y y - 2*(inner ℝ x y)^2+1 := by
  have cs := real_inner_mul_inner_self_le x y
  rw [unit,one_mul] at cs
  nlinarith only [cs]

/-- The existing OPH sine shell fixes its kinetic slope. Two distinctive
spatial phases and the same intrinsic temporal return force that slope to zero. -/
theorem flat_kinetic {c1 c2 g k : ℝ} (distinct : c1 ≠ c2)
    (same : g+k*c1 = g+k*c2) : k=0 := by
  have product : k * (c1-c2)=0 := by linarith only [same]
  exact (mul_eq_zero.mp product).resolve_right (sub_ne_zero.mpr distinct)

/-- Applying the existing finite OPH phase-shell implication twice at the
same temporal frequency and distinct measured spatial half-angle squares. -/
theorem flat_OPH_shell {a b ω k₁ k₂ : ℝ}
    (one : Real.cos ω = Real.cos a * Real.cos b + Real.sin a * Real.sin b * Real.cos k₁)
    (two : Real.cos ω = Real.cos a * Real.cos b + Real.sin a * Real.sin b * Real.cos k₂)
    (spatial : Real.sin (k₁/2)^2 ≠ Real.sin (k₂/2)^2) :
    Real.sin a * Real.sin b = 0 := by
  exact flat_kinetic spatial ((OPH.ClockedMatterWave.lattice_phase_shell one).symm.trans
    (OPH.ClockedMatterWave.lattice_phase_shell two))

end OPH.MamenasVisser.AutonomousModes
