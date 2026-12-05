import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.ShellMass

/-- In the linearized vacuum exterior r₁a₁ and r₂a₂ have the same interior offset.
Their difference determines the mass length, without measuring acceleration. -/
theorem two_areas {r s a b μ C : ℝ} (hr : 0 < r) (hrs : r < s)
    (inner : r*a = C - 4*Real.pi*μ*r^2) (outer : s*b = C - 4*Real.pi*μ*s^2) :
    (r*a-s*b)/(4*Real.pi*(s^2-r^2)) = μ := by
  have hsq : 0 < s^2-r^2 := by nlinarith [sq_nonneg (s-r), mul_pos hr (sub_pos.mpr hrs)]
  apply (div_eq_iff (mul_ne_zero (mul_ne_zero (by norm_num) Real.pi_ne_zero) hsq.ne')).2
  rw [inner, outer]
  ring

/-- A third copy of an equal response fails the affine law in squared radius
whenever there are three distinct positive radii and the response is nonzero. -/
theorem same_response_at_three {r s t a μ C : ℝ} (hrs : r < s) (hst : s < t)
    (inner : r*a = C - 4*Real.pi*μ*r^2) (middle : s*a = C - 4*Real.pi*μ*s^2)
    (outer : t*a = C - 4*Real.pi*μ*t^2) : a = 0 := by
  have pair (i j : ℝ) (hij : i < j) (hi : i*a=C-4*Real.pi*μ*i^2)
      (hj : j*a=C-4*Real.pi*μ*j^2) : a = -4*Real.pi*μ*(i+j) := by
    have fact : (j-i)*(a+4*Real.pi*μ*(i+j)) = 0 := by
      linear_combination hj-hi
    have hzero := (mul_eq_zero.mp fact).resolve_left (sub_ne_zero.mpr hij.ne')
    linarith
  have h₁ := pair r s hrs inner middle
  have h₂ := pair s t hst middle outer
  have hz : (t-r)*(4*Real.pi*μ) = 0 := by linear_combination h₂-h₁
  have h := (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr (lt_trans hrs hst).ne')
  rw [h₁]
  linear_combination -(r+s)*h

/-- Error carried through the inversion. e and f bound the two residuals
after weighting by their measured radii, including the weak-field error. -/
theorem mass_length_error {k measured μ u v e f : ℝ} (hk : 0 < k)
    (balance : k*(measured-μ)=u-v) (hu : |u| ≤ e) (hv : |v| ≤ f) :
    |measured-μ| ≤ (e+f)/k := by
  apply (le_div_iff₀ hk).2
  calc
    |measured-μ| * k = |k*(measured-μ)| := by rw [abs_mul, abs_of_pos hk, mul_comm]
    _ = |u-v| := by rw [balance]
    _ ≤ |u|+|v| := abs_sub u v
    _ ≤ e+f := add_le_add hu hv

/-- A smooth static lapse variation can leave the rest contraction fixed, even
on an isotropic spatial ball. A second timelike projection resolves the jet. -/
theorem isotropic_moving_difference (K ε : ℝ) :
    ((5/3 : ℝ)^2 * (3*K) + (4/3 : ℝ)^2 * (4*ε-K)) -
    ((5/3 : ℝ)^2 * (3*K) + (4/3 : ℝ)^2 * (-K)) = 64*ε/9 := by ring

assert_no_sorry isotropic_moving_difference

/-- If no shell encloses a greater mass increase than the exterior, a
resolved positive volume difference with positive survey weights gives
a lower bound on the exterior mass increase. The error covers the volume
reading and the shell approximation. -/
theorem positive_shell_bound {ι : Type*} (s : Finset ι) (weight enclosed : ι → ℝ)
    {exterior measured error : ℝ} (hw : ∀ i ∈ s, 0 ≤ weight i)
    (hprofile : ∀ i ∈ s, enclosed i ≤ exterior)
    (hread : measured - error ≤ ∑ i ∈ s, weight i * enclosed i)
    (htotal : 0 < ∑ i ∈ s, weight i) (hresolved : error < measured) :
    0 < exterior ∧ (measured - error) / (∑ i ∈ s, weight i) ≤ exterior := by
  have bound : measured - error ≤ (∑ i ∈ s, weight i) * exterior := by
    rw [Finset.sum_mul]
    exact hread.trans (Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (hprofile i hi) (hw i hi))
  have ratio : (measured-error) / (∑ i ∈ s, weight i) ≤ exterior := by
    apply (div_le_iff₀ htotal).mpr
    rw [mul_comm]
    exact bound
  exact ⟨lt_of_lt_of_le (div_pos (sub_pos.mpr hresolved) htotal) ratio, ratio⟩

assert_no_sorry positive_shell_bound
assert_no_sorry two_areas
assert_no_sorry same_response_at_three
assert_no_sorry mass_length_error
end OPH.ReciprocalSeam.ShellMass
