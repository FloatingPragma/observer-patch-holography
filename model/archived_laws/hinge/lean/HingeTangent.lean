import ObserverPatchHolography.EinsteinBranch.Entropy

/-!
The balanced Hinge preparation has sixteen equally weighted settings on
the four links. The regional detector retains their three incident counts.
Refining that record by the setting within its fibre adds log m to the
entropy in a sector with m compatible settings. This file concerns that
explicit finite record and does not identify a spacetime stress tensor.
-/

open OPH.EinsteinBranch
noncomputable section

namespace Hinge.Tangent

variable {α : Type} [Fintype α]

def expanded (p : α → ℝ) (m : α → ℕ) (v : α → ℝ) (t : ℝ) : ℝ :=
  ∑ i, (p i + t * v i) * (Real.log (m i : ℝ) - Real.log (p i + t * v i))

theorem entropy_slope (p v : α → ℝ) (m : α → ℕ)
    (hp : ∀ i, 0 < p i) (hv : ∑ i, v i = 0) :
    HasDerivAt (expanded p m v)
      (∑ i, v i * (Real.log (m i : ℝ) - Real.log (p i))) 0 := by
  have h (i : α) :
      HasDerivAt (fun t : ℝ => (p i + t * v i) *
        (Real.log (m i : ℝ) - Real.log (p i + t * v i)))
        (v i * (Real.log (m i : ℝ) - Real.log (p i)) - v i) 0 := by
    have hl : HasDerivAt (fun t : ℝ => p i + t * v i) (v i) 0 := by
      simpa using (((hasDerivAt_id' (0 : ℝ)).mul_const (v i)).const_add (p i))
    have hn : p i + 0 * v i ≠ 0 := by simpa using (hp i).ne'
    have hd := hl.mul ((hl.log hn).const_sub (Real.log (m i : ℝ)))
    convert hd using 1
    simp only [zero_mul, add_zero]
    have hne := (hp i).ne'
    field_simp
    ring
  have hs := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => h i)
  rw [Finset.sum_sub_distrib, hv, sub_zero] at hs
  exact hs

def times (r : ℝ) : ℝ →ₗ[ℝ] ℝ := r • LinearMap.id

@[simp] theorem times_apply (r t : ℝ) : times r t = r * t := rfl

/-- Each choice of v gives one line in the simplex. Cost is read in bits. -/
def readings (p v cost : α → ℝ) (m : α → ℕ) : FiniteFirstLawData ℝ where
  entropyDifferential := times (deriv (expanded p m v) 0)
  modularPairing := times (∑ i, v i * (Real.log (m i : ℝ) - Real.log (p i)))
  bulkPairing := times ((∑ i, v i * (cost i * Real.log 2)) / (2 * Real.pi))
  centralPairing := times (∑ i, v i * (Real.log 16 - cost i * Real.log 2))
  edgeDifferential := times (∑ i, v i * Real.log (m i : ℝ))

theorem premises (p v cost : α → ℝ) (m : α → ℕ)
    (hp : ∀ i, 0 < p i) (hv : ∑ i, v i = 0)
    (hm : ∀ i, p i = (m i : ℝ) / 16)
    (hc : ∀ i, -Real.log (p i) = cost i * Real.log 2) :
    FiniteFirstLawPremises (readings p v cost m) := by
  have he (i : α) : Real.log 16 - cost i * Real.log 2 = Real.log (m i : ℝ) := by
    rw [← hc i, hm i]
    have hpos : 0 < (m i : ℝ) := by have := hp i; rw [hm i] at this; linarith
    rw [Real.log_div hpos.ne' (by norm_num)]
    ring
  have hsplit : (∑ i, v i * (Real.log (m i : ℝ) - Real.log (p i))) =
      (∑ i, v i * (cost i * Real.log 2)) + ∑ i, v i * (Real.log 16 - cost i * Real.log 2) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro i _
    rw [he i, ← hc i]
    ring
  refine ⟨?_, ?_, ?_⟩
  · simp [readings, (entropy_slope p v m hp hv).deriv]
  · apply LinearMap.ext
    intro t
    simp only [readings, LinearMap.add_apply, LinearMap.smul_apply, times_apply, smul_eq_mul]
    rw [hsplit, add_mul, ← mul_assoc (2 * Real.pi), mul_div_cancel₀ _ (by positivity : 2 * Real.pi ≠ 0)]
  · simp [readings, he]

theorem measured_first_law (p v cost : α → ℝ) (m : α → ℕ)
    (hp : ∀ i, 0 < p i) (hv : ∑ i, v i = 0)
    (hm : ∀ i, p i = (m i : ℝ) / 16)
    (hc : ∀ i, -Real.log (p i) = cost i * Real.log 2) :
    deriv (expanded p m v) 0 =
      (∑ i, v i * (cost i * Real.log 2)) + ∑ i, v i * Real.log (m i : ℝ) := by
  have H := finite_bulk_edge_central_first_law _ (premises p v cost m hp hv hm hc) 1
  simp only [readings, times_apply, mul_one] at H
  rwa [mul_div_cancel₀ _ (by positivity : 2 * Real.pi ≠ 0)] at H

#print axioms entropy_slope
#print axioms premises
#print axioms measured_first_law

end Hinge.Tangent
end
