import ObserverPatchHolography.EinsteinBranch.SourceWeighing
import ObserverPatchHolography.EinsteinBranch.StaticScalarReadout

set_option autoImplicit false

/-!
# One unit of work and a survey of unchanged clocks

All quantities are differences between two preparations in common units.
Use either cut in THEORY.md separately. The work contrast inside is one.
The clock, force-balance and field equations below are hypotheses of
`SourceWeighing.source_budget`. See the observer-spacetime paper, eq:newton
and “Clocks outside any source”. The finite cut need not be a sphere.

The last section checks a proposed second measurement with four light rays.
Its calibrations and the identification of work with a source of gravity
remain separate physical premises.
-/

namespace OPH.EinsteinBranch.WorkClock

open scoped BigOperators
open SourceWeighing StaticScalar

noncomputable section

variable {Home : Type*} (cut : Finset (Home × Home))
    (w : Home × Home → ℝ) (φ : Home → ℝ)

/-- Oriented outgoing contacts. Both arms use the same weights.
`φ` is the change of log lapse inferred from the clock survey. -/
def flux : ℝ := ∑ e ∈ cut, w e * (φ e.2 - φ e.1)

/-- A common offset drops out without knowing any distance scale. -/
theorem flux_zero (c : ℝ) (same : ∀ i, φ i = c) : flux cut w φ = 0 := by
  simp [flux, same]

theorem flux_bound (c ε : ℝ) (survey : ∀ i, |φ i - c| ≤ ε) :
    |flux cut w φ| ≤ 2 * ε * ∑ e ∈ cut, |w e| := by
  unfold flux
  rw [Finset.mul_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum ?_)
  intro e _
  have step : |φ e.2 - φ e.1| ≤ 2 * ε := by
    obtain ⟨l, u⟩ := abs_le.mp (survey e.1)
    obtain ⟨l', u'⟩ := abs_le.mp (survey e.2)
    apply abs_le.mpr
    constructor <;> linarith
  rw [abs_mul, mul_comm (2 * ε)]
  exact mul_le_mul_of_nonneg_left step (abs_nonneg _)

variable (κ mass uncovered pressure rim bulk residual : ℝ)
    (hk : κ ≠ 0) (clock : flux cut w φ = κ * mass / 2)
    (virial : pressure = rim - bulk)
    (poisson : flux cut w φ = κ * ((1 + uncovered) + pressure) / 2 + κ * residual / 2)

include hk clock virial poisson in
/-- One unit more work, identical relative rates. The pressure support
and remaining corrections must cancel the whole work difference. -/
theorem one_unit (c : ℝ) (same : ∀ i, φ i = c) :
    mass = 0 ∧ uncovered + rim - bulk + residual = -1 := by
  have b := source_budget mass 1 uncovered pressure rim bulk residual
    (flux cut w φ) κ hk clock virial poisson
  have h : κ * mass = 0 := by linarith [flux_zero cut w φ c same]
  have zero := (mul_eq_zero.mp h).resolve_left hk
  exact ⟨zero, by linarith⟩

include hk clock virial poisson in
/-- For uncertain relative rates the conversion depends on the total
absolute boundary weight and the coupling. -/
theorem one_unit_bound (c ε eU eR eB eZ : ℝ) (survey : ∀ i, |φ i - c| ≤ ε)
    (hu : |uncovered| ≤ eU) (hr : |rim| ≤ eR) (hb : |bulk| ≤ eB)
    (hz : |residual| ≤ eZ) :
    1 ≤ eU + eR + eB + eZ + (4 * ε * ∑ e ∈ cut, |w e|) / |κ| := by
  have b := source_budget mass 1 uncovered pressure rim bulk residual
    (flux cut w φ) κ hk clock virial poisson
  have err := source_error mass 1 uncovered rim bulk residual eU eR eB eZ b hu hr hb hz
  have m : |mass| ≤ (4 * ε * ∑ e ∈ cut, |w e|) / |κ| := by
    rw [le_div_iff₀ (abs_pos.mpr hk), mul_comm, ← abs_mul,
      show κ * mass = 2 * flux cut w φ by linarith,
      abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
    linarith [flux_bound cut w φ c ε survey]
  linarith [(abs_le.mp err).1, le_abs_self mass]

/-! ## Independent curvature measurements in one orthonormal frame

Take `B` to be the source stress difference. Under the vacuum-subtracted
Einstein relation, `staticScalar B` is the change in Ricci₀₀ divided by κ.
For each null direction, trace reversal drops out, so `quadOf B k` is
the corresponding Ricci focusing divided by κ. These are proposed
readings. A passive contact count alone establishes neither calibration.
-/

/-- Four tetrahedral directions with common time normalization. -/
def ray (a : ℝ) : Fin 4 → V 3 :=
  ![![1, a, a, a], ![1, a, -a, -a], ![1, -a, a, -a], ![1, -a, -a, a]]

theorem ray_null (a : ℝ) (ha : a ^ 2 = 1 / 3) (r : Fin 4) :
    quadOf (eta 3) (ray a r) = 0 ∧ ray a r 0 = 1 := by
  fin_cases r <;> norm_num [ray, quadOf, bilinOf, eta, Fin.sum_univ_succ] <;> nlinarith

def focusing (B : Mat 3) (a : ℝ) : ℝ := (∑ r, quadOf B (ray a r)) / 4

/-- All off-diagonal terms cancel, even for anisotropic pressure. -/
theorem focusing_mean (B : Mat 3) (a : ℝ) (ha : a ^ 2 = 1 / 3) :
    focusing B a = B 0 0 + (B 1 1 + B 2 2 + B 3 3) / 3 := by
  simp [focusing, Fin.sum_univ_four, ray, quadOf_expand]
  linear_combination (B 1 1 + B 2 2 + B 3 3) * ha

/-- Combining both readings eliminates the pressure trace. -/
theorem density (B : Mat 3) (a : ℝ) (ha : a ^ 2 = 1 / 3) :
    B 0 0 = 3 * focusing B a / 2 - staticScalar B := by
  rw [focusing_mean B a ha, staticScalar]
  ring

theorem density_bound (B : Mat 3) (a eN eC : ℝ) (ha : a ^ 2 = 1 / 3)
    (light : |focusing B a| ≤ eN) (clocks : |staticScalar B| ≤ eC) :
    |B 0 0| ≤ 3 * eN / 2 + eC := by
  obtain ⟨nl, nu⟩ := abs_le.mp light
  obtain ⟨cl, cu⟩ := abs_le.mp clocks
  rw [density B a ha, abs_le]
  constructor <;> linarith

assert_no_sorry flux_zero
assert_no_sorry flux_bound
assert_no_sorry one_unit
assert_no_sorry one_unit_bound
assert_no_sorry ray_null
assert_no_sorry focusing_mean
assert_no_sorry density
assert_no_sorry density_bound

end
end OPH.EinsteinBranch.WorkClock
