import ObserverPatchHolography.EinsteinBranch.TaggedClockCurrent

namespace OPH.EinsteinBranch.LoadedEndpoint

open TaggedClockCurrent (contact)

/-- Mean contact-clock energy after a coherent native magnitude-two write.
The two reversal parities are equiprobable. The unit-filled endpoint word recovers. -/
noncomputable def written (k : ℝ) (a b : ℕ) : ℝ :=
  if a = 1 ∧ b = 1 then 0 else 4*k+1/2

noncomputable def writeResponse (k : ℝ) (probe stock : ℕ) : ℝ :=
  contact k probe stock - contact k 1 stock - (written k probe stock - written k 1 stock)

noncomputable def ordinary (k : ℝ) (probe stock : ℕ) : ℝ :=
  contact k probe 1 + contact k 1 stock - contact k probe stock - contact k 1 1

theorem native_contact_differences (k : ℝ) (q : ℕ) (hq : q = 0 ∨ q = 2) :
    writeResponse k q 1 = -3*k ∧
    (writeResponse k q 0 + writeResponse k q 2)/2 = k-1/4 ∧
    (ordinary k q 0 + ordinary k q 2)/2 = 3/4 := by
  rcases hq with rfl | rfl <;> refine ⟨?_,?_,?_⟩ <;>
    norm_num [writeResponse, ordinary, written, contact] <;> ring

/-- Averaging the two probe signs removes the unknown charge of each occupied port. -/
theorem even_ordinary_read (k : ℝ) (t : ℕ) (ht : t = 0 ∨ t = 1 ∨ t = 2) :
    (ordinary k 0 t + ordinary k 2 t)/2 = if t = 1 then 0 else 3/4 := by
  rcases ht with rfl | rfl | rfl <;> norm_num [ordinary, contact] <;> ring

/-- Every start is retained. Changing the coincidence probability at fixed
marginals extracts the interaction between the write and delivery. -/
theorem complete_ensemble (a b c f g h j : ℝ) :
    ((a+c)*f+(b-c)*g+(b-c)*h+(a+c)*j) -
        (a*f+b*g+b*h+a*j) = c*((j-g)-(h-f)) := by ring

/-- Twice the current derivative from the regional entropy and independently
calibrated insertion clocks, in the linked delivery experiment. -/
theorem entropy_to_current (k d odds : ℝ) (q : ℕ) (hq : q = 0 ∨ q = 2) (h : odds ≠ 0) :
    d*((writeResponse k q 0+writeResponse k q 2)/2-writeResponse k q 1) =
      (2*d*odds)*(4*k-1/4)/(2*odds) := by
  rw [(native_contact_differences k q hq).1,(native_contact_differences k q hq).2.1]
  field_simp
  ring

theorem positive_current (k d : ℝ) (hk : 1/16 < k) (hd : 0 < d) :
    0 < d*(4*k-1/4) := mul_pos hd (by linarith)

theorem coincidence_work (k : ℝ) :
    ((written k 1 0+written k 1 2)/2-written k 1 1) -
      ((contact k 1 0+contact k 1 2)/2-contact k 1 1) = 3*k := by
  norm_num [written,contact]
  ring

/-- No replacement of the signed source by ordinary stock at its material
address reproduces an outside edge and an edge whose ends both contact it. -/
theorem no_common_site_mass (k d : ℝ) (hk : 1/16 < k) (hd : 0 < d) :
    ¬ ∃ m : ℝ, m*(3/4)=d*(4*k-1/4) ∧ m*0=d*(4*k-1/4) := by
  rintro ⟨m,_,h⟩
  have hp := positive_current k d hk hd
  linarith [show m*0=0 by ring]

/-- Each exclusive aperture sees between zero and the total occupied stock,
regardless of signs, correlations, placement or quantum coherence of spectators. -/
theorem exposure_bounds {ι : Type*} (sites : Finset ι) (p weight : ι → ℝ)
    (hp : ∀ i ∈ sites, 0 ≤ p i)
    (hw : ∀ i ∈ sites, 0 ≤ weight i ∧ weight i ≤ 1) :
    0 ≤ ∑ i ∈ sites, weight i*p i ∧
    ∑ i ∈ sites, weight i*p i ≤ ∑ i ∈ sites, p i := by
  constructor
  · exact Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi).1 (hp i hi))
  · exact Finset.sum_le_sum (fun i hi => by
      simpa using mul_le_mul_of_nonneg_right (hw i hi).2 (hp i hi))

theorem arbitrary_ordinary_censuses (xs ys xd yd ns nd : ℝ)
    (hxs : xs ≤ ns) (hys : 0 ≤ ys) (hxd : 0 ≤ xd) (hyd : yd ≤ nd) :
    3/4*(xs-ys-xd+yd) ≤ 3/4*(ns+nd) := by linarith

/-- Each exposed neighbour costs at least κ+1/2 on its blank seam beside
a sharp unit-filled arm. Other active native terms have nonnegative energy. -/
theorem active_work_bound (k x y energy : ℝ) (hk : 0 ≤ k) (hy : 0 ≤ y)
    (h : (k+1/2)*x ≤ energy) : 3/4*(x-y) ≤ 3*energy/(4*(k+1/2)) := by
  apply (le_div_iff₀ (by linarith : 0 < 4*(k+1/2))).2
  have hy' := mul_nonneg (show 0 ≤ k+1/2 by linarith) hy
  nlinarith

theorem measured_source_exceeds_census :
    (3/4:ℝ)*(1/2+1/2) < (51/1024:ℝ)*(4*8-1/4) := by norm_num

/-- For any pair of marginally fair bits the coincidence is at most one half.
Even perfect correlation bounds a one-partner transfer relative to independence. -/
theorem fair_partner_ceiling (p11 p10 k : ℝ) (h : p11+p10=1/2)
    (hn : 0 ≤ p10) (hk : 1/16 ≤ k) :
    (p11-1/4)*(16*k-1)/3 ≤ (16*k-1)/12 := by
  have hd : p11-1/4 ≤ 1/4 := by linarith
  have hg : 0 ≤ 16*k-1 := by linarith
  nlinarith [mul_le_mul_of_nonneg_right hd hg]

/-- For any finite additive population with the same spatial readout weights,
the two calibrated mass forecasts retain their fixed ratio at native price eight. -/
theorem population_work_and_current {ι : Type*} (sites : Finset ι) (weight excess : ι → ℝ) :
    (∑ i ∈ sites, weight i * excess i * (127/3)) =
      (2159/24) * (∑ i ∈ sites, weight i * excess i * (24/51)) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by ring)

assert_no_sorry native_contact_differences
assert_no_sorry even_ordinary_read
assert_no_sorry complete_ensemble
assert_no_sorry entropy_to_current
assert_no_sorry positive_current
assert_no_sorry coincidence_work
assert_no_sorry no_common_site_mass
assert_no_sorry exposure_bounds
assert_no_sorry arbitrary_ordinary_censuses
assert_no_sorry active_work_bound
assert_no_sorry measured_source_exceeds_census
assert_no_sorry fair_partner_ceiling
assert_no_sorry population_work_and_current

#print axioms native_contact_differences
#print axioms even_ordinary_read
#print axioms complete_ensemble
#print axioms entropy_to_current
#print axioms positive_current
#print axioms coincidence_work
#print axioms no_common_site_mass
#print axioms exposure_bounds
#print axioms arbitrary_ordinary_censuses
#print axioms active_work_bound
#print axioms measured_source_exceeds_census
#print axioms fair_partner_ceiling
#print axioms population_work_and_current

end OPH.EinsteinBranch.LoadedEndpoint
