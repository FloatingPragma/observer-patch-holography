import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.DirectionalSources

/-- Two calibrated ray columns bound the signed radial reading at their common receiver. -/
theorem signed_column_bounds {inward outward a b c d : ℝ}
    (ha : a ≤ inward) (hb : inward ≤ b) (hc : c ≤ outward) (hd : outward ≤ d) :
    a - d ≤ inward - outward ∧ inward - outward ≤ b - c :=
  ⟨sub_le_sub ha hd, sub_le_sub hb hc⟩

/-- At threshold h, a receiver with occupancy between zero and c can receive
at most c times the positive excess of its angular weight over h. -/
theorem angular_threshold (w h p c : ℝ) (hp : 0 ≤ p) (hc : p ≤ c) :
    w*p ≤ h*p + max (w-h) 0*c := by
  have residual : (w-h)*p ≤ max (w-h) 0*c := calc
    (w-h)*p ≤ max (w-h) 0*p := mul_le_mul_of_nonneg_right (le_max_left _ _) hp
    _ ≤ _ := mul_le_mul_of_nonneg_left hc (le_max_right _ _)
  linarith only [residual]

/-- Any placement of bounded occupancies with a measured total budget obeys
the same threshold bound, even when some force weights point outward. -/
theorem angular_budget {I : Type*} [Fintype I] (w p : I → ℝ) (h c budget : ℝ)
    (hh : 0 ≤ h) (hp : ∀ i, 0 ≤ p i) (hc : ∀ i, p i ≤ c)
    (hb : ∑ i, p i ≤ budget) :
    ∑ i, w i*p i ≤ h*budget + ∑ i, max (w i-h) 0*c := by
  calc
    ∑ i, w i*p i ≤ ∑ i, (h*p i + max (w i-h) 0*c) :=
      Finset.sum_le_sum fun i _ => angular_threshold _ _ _ _ (hp i) (hc i)
    _ = h*(∑ i, p i) + ∑ i, max (w i-h) 0*c := by
      rw [Finset.sum_add_distrib, Finset.mul_sum]
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_left hb hh) le_rfl

/-- A signed shell meter whose weights sum to zero removes any common density. -/
theorem uniform_shell_cancel {I : Type*} [Fintype I] (w p : I → ℝ) (base : ℝ)
    (hw : ∑ i, w i = 0) :
    ∑ i, w i*(p i-base) = ∑ i, w i*p i := by
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, hw, zero_mul, sub_zero]

/-- Two opposite radial measurements remove an unknown common acceleration. -/
theorem opposite_orbit (left right bulk : ℝ) :
    ((left-bulk)+(right+bulk))/2 = (left+right)/2 := by ring

/-- If the ordinary squared speed exceeds the measured upper limit, an everywhere
inward additional acceleration at this orbit also exceeds it. -/
theorem inward_speed_excluded {ordinary extra limit : ℝ}
    (above : limit < ordinary) (inward : 0 ≤ extra) : limit < ordinary+extra :=
  lt_of_lt_of_le above (le_add_of_nonneg_right inward)

/-- An orbital lower requirement and an aperture upper allowance can exclude
an entire interval of source scales for every common nonnegative mass gain. -/
theorem disjoint_gain {required allowed orbitMax clusterMin gain : ℝ}
    (ho : 0 ≤ orbitMax) (hc : 0 ≤ clusterMin)
    (orbit : required ≤ gain*orbitMax) (cluster : gain*clusterMin ≤ allowed)
    (disjoint : allowed*orbitMax < required*clusterMin) : False := by
  have bad : required*clusterMin ≤ allowed*orbitMax := calc
    required*clusterMin ≤ (gain*orbitMax)*clusterMin :=
      mul_le_mul_of_nonneg_right orbit hc
    _ = (gain*clusterMin)*orbitMax := by ring
    _ ≤ allowed*orbitMax := mul_le_mul_of_nonneg_right cluster ho
  exact (not_lt_of_ge bad) disjoint

assert_no_sorry signed_column_bounds
assert_no_sorry angular_threshold
assert_no_sorry angular_budget
assert_no_sorry uniform_shell_cancel
assert_no_sorry opposite_orbit
assert_no_sorry inward_speed_excluded
assert_no_sorry disjoint_gain

#print axioms signed_column_bounds
#print axioms angular_threshold
#print axioms angular_budget
#print axioms uniform_shell_cancel
#print axioms opposite_orbit
#print axioms inward_speed_excluded
#print axioms disjoint_gain

end OPH.EinsteinBranch.DirectionalSources
