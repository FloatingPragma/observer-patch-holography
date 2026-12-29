import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A finite electroweak turn in the doublet frame and a relative-phase
test on two prepared samples. Neither the gauge action nor the optical
sampling rule is inferred from ordinary payment records by this file. -/
namespace OPH.OpticalElectric

/-- A weak SU(2) matrix has rows (a,b), (−bar b,bar a).
The scalar doublet with 6Y=3 transforms by multiplying that matrix by z³.
These are the two components of its action on the lower vacuum vector. -/
theorem vacuum_fixed (z a b : ℂ) (unit : z * star z = 1) :
    (z^3 * b = 0 ∧ z^3 * star a = 1) ↔ (b = 0 ∧ a = z^3) := by
  have nonzero : z ≠ 0 := by intro hz; simp [hz] at unit
  have norm : z^3 * star (z^3) = 1 := by rw [star_pow, ← mul_pow, unit, one_pow]
  constructor
  · rintro ⟨off, fixed⟩
    have eq : star a = star (z^3) := mul_left_cancel₀ (pow_ne_zero 3 nonzero) (fixed.trans norm.symm)
    exact ⟨(mul_eq_zero.mp off).resolve_left (pow_ne_zero 3 nonzero), by simpa using congrArg star eq⟩
  · rintro ⟨rfl, rfl⟩
    exact ⟨mul_zero _, norm⟩

/-- On a weight with n=2T₃ and q=6Y the resulting phase exponent is 6Q. -/
theorem weight_action (z : ℂˣ) (n q : ℤ) :
    (z ^ (3 : ℤ)) ^ n * z ^ q = z ^ (3*n + q) := by rw [zpow_add, zpow_mul]

/-- For sharp total characters o,b,d on blank, B and D, a half increment
forces a finite character identity; unknown integer windings drop out. -/
theorem half_character (z : ℂˣ) {o b d : ℤ} (half : 2*(b-o) = d-o) :
    (z^b)^2 = z^o * z^d := by
  rw [pow_two, ← zpow_add, ← zpow_add, show b+b=o+d by omega]

theorem blank_excludes_half {o b d : ℂˣ} (blank : b = o) (signal : d ≠ o) :
    b^2 ≠ o*d := by
  rw [blank, pow_two]
  exact fun h => signal (mul_left_cancel h).symm

/-- At a common exposure a half-scaled charge distribution gives phases θ
at B and 2θ at D. Balanced, visibility-corrected in-phase probabilities
are averaged over the same finite weights, including the enrollment losses
in the physical calibration. Unit visibility is a special case. -/
theorem half_bright_bound {ι : Type*} (s : Finset ι) (w θ : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ w i) (mass : ∑ i ∈ s, w i = 1) (pB pD : ℝ)
    (b : 2*pB-1 = ∑ i ∈ s, w i * Real.cos (θ i))
    (d : 2*pD-1 = ∑ i ∈ s, w i * Real.cos (2*θ i)) :
    |2*pB-1| ≤ Real.sqrt pD := by
  let m := 2*pB-1
  let c := fun i => Real.cos (θ i)
  have mean : ∑ i ∈ s, w i * c i = m := b.symm
  have doubled : ∑ i ∈ s, w i * Real.cos (2*θ i) =
      (∑ i ∈ s, w i * (c i)^2) * 2 - ∑ i ∈ s, w i := by
    rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [Real.cos_two_mul]
    dsimp [c]; ring
  have second : ∑ i ∈ s, w i * (c i)^2 = pD := by rw [doubled, mass] at d; linarith
  have variance : ∑ i ∈ s, w i * (c i - m)^2 =
      (∑ i ∈ s, w i * (c i)^2) - (∑ i ∈ s, w i * c i)*(2*m) + (∑ i ∈ s, w i)*m^2 := by
    rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _; ring
  have h := Finset.sum_nonneg (fun i hi => mul_nonneg (pos i hi) (sq_nonneg (c i-m)))
  rw [variance, second, mean, mass] at h
  have sq : m^2 ≤ pD := by nlinarith
  simpa [Real.sqrt_sq_eq_abs, m] using Real.sqrt_le_sqrt sq

end OPH.OpticalElectric
