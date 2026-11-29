import ObserverPatchHolography.EinsteinBranch.SharedApertures

namespace OPH.EinsteinBranch.TaggedClockCurrent

/-- Localized ordinary endpoints give this stopped energy on an open link. -/
noncomputable def contact (k : ℝ) (a b : ℕ) : ℝ :=
  k * ((a : ℝ) - (b : ℝ)) ^ 2 + (if a = b then 0 else 1/2)

/-- Difference of arm energies when a formerly empty neighbour receives a mobile double. -/
noncomputable def ordinaryIncrement (k : ℝ) (q : ℕ) : ℝ :=
  contact k q 0 + contact k 0 2 - contact k q 2 - contact k 0 0

theorem ordinary_calibrations (k : ℝ) :
    ordinaryIncrement k 1 = 4*k+1/2 ∧ ordinaryIncrement k 2 = 8*k+1 := by
  constructor <;> norm_num [ordinaryIncrement, contact] <;> ring

/-- Conditional on the remote tag, changing the left write probability changes
any detector outcome by the same excess times its separately measured write contrast. -/
theorem tagged_mixture (w r blank written : ℝ) :
    ((1-(w+r))*blank+(w+r)*written) - ((1-w)*blank+w*written) =
      r*(written-blank) := by ring

theorem normalized_rest_clock (k q : ℝ) (n : ℕ) (hk : k ≠ 0) (hq : q ≠ 0) :
    (-(k*q^2)*(n:ℝ))/(6*k*q^2) = -(n:ℝ)/6 := by
  field_simp

/-- At the released edge, the plus/minus phase contrast has derivative Ey-Ex.
Half of it is the derivative of the incoming probability current. -/
theorem charge_to_inward_current (r logOdds k q : ℝ) (h : logOdds ≠ 0) :
    (r*logOdds)*(k*q^2 + 1/2)/(2*logOdds) = r*(k*q^2 + 1/2)/2 := by
  field_simp

/-- Each occupied ordinary neighbour contributes its signed near-arm minus far-arm
weight. This includes arbitrary fractional exposure or mixtures at fixed apertures. -/
theorem all_mobile_doubles {ι : Type*} (s : Finset ι) (exposure : ι → ℝ) (k : ℝ) :
    (∑ i ∈ s, exposure i * ordinaryIncrement k 2) =
      2*(∑ i ∈ s, exposure i * ordinaryIncrement k 1) := by
  rw [(ordinary_calibrations k).1, (ordinary_calibrations k).2, Finset.mul_sum]
  exact Finset.sum_congr rfl (fun _ _ => by ring)

/-- The two tagged source slopes have a strictly positive excess over the
ordinary relation at every material price above one quarter and positive tag excess. -/
theorem incompatible_attraction (k r : ℝ) (hk : 1/4 < k) (hr : 0 < r) :
    0 < r*(4*k+1/2) - 2*(r*(k+1/2)) := by
  have h : 0 < 2*k-1/2 := by linarith
  convert mul_pos hr h using 1
  ring

theorem no_common_ordinary_exposure (k r : ℝ) (hk : 1/4 < k) (hr : 0 < r) :
    ¬ ∃ d : ℝ, d*ordinaryIncrement k 1 = r*(k+1/2) ∧
      d*ordinaryIncrement k 2 = r*(4*k+1/2) := by
  rintro ⟨d,h₁,h₂⟩
  have a := ordinary_calibrations k
  rw [a.1] at h₁
  rw [a.2] at h₂
  have h := incompatible_attraction k r hk hr
  rw [← h₁, ← h₂] at h
  linarith [show d*(8*k+1)-2*(d*(4*k+1/2))=0 by ring]

assert_no_sorry ordinary_calibrations
assert_no_sorry tagged_mixture
assert_no_sorry normalized_rest_clock
assert_no_sorry charge_to_inward_current
assert_no_sorry all_mobile_doubles
assert_no_sorry incompatible_attraction
assert_no_sorry no_common_ordinary_exposure

#print axioms ordinary_calibrations
#print axioms tagged_mixture
#print axioms normalized_rest_clock
#print axioms charge_to_inward_current
#print axioms all_mobile_doubles
#print axioms incompatible_attraction
#print axioms no_common_ordinary_exposure

end OPH.EinsteinBranch.TaggedClockCurrent
