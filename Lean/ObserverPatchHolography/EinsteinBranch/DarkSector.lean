import ObserverPatchHolography.EinsteinBranch.SmallBall

/-!
# Generic dark sector and the modular-anomaly source

The rest-frame Einstein relation of `SmallBall.lean` reads the stress
contraction as one real number.  On the Einstein branch that number is the
modular-charge stress of the screen: every source carrying modular charge
enters it, and the universal-coupling clause says that nothing else
distinguishes one source from another in the geometry response.  This module
records the algebraic consequences.

* A finite source family splits into luminous and non-luminous members.  Under
  universal coupling the geometry responds to the total modular charge, so the
  luminous-only Einstein relation holds exactly when the non-luminous charge
  vanishes (`luminousOnlyRelation_iff_darkStress_eq_zero`).  A geometric
  excess over the luminous prediction forces a non-luminous source with
  nonzero charge (`exists_dark_source_of_geometric_excess`).  This is the
  sense in which a dark sector is generic rather than optional.
* The candidate dark source is the anomalous modular energy carried on overlap
  collars, the Einstein branch's controlled finite-stage remainder.  Its
  rest-frame stress is bounded by the collar recovery defect
  (`anomalousStress_abs_le`), vanishes at full recovery
  (`anomalousStress_eq_zero_of_recovered`), and tends to zero along any
  family whose recovery defect tends to zero at fixed radius and bounded
  collar constant (`anomalousStress_tendsto_zero`). On shrinking balls, a
  specified limiting stress fixes the fourth-order coefficient of the collar
  energy (`anomalousStress_tendsto_iff_normalized_residual`).
* A conserved comoving charge dilutes as the inverse cube of the scale factor
  (`comovingDensity_mul_scale_cubed`), the cold-background scaling.
* The deep-regime anomalous density with linear enclosed mass,
  `rho_A = sqrt(Mb a0 / G) / (4 pi r^2)`, gives the deep radial-acceleration
  relation `a_A = sqrt(a_b a0)`, a flat rotation curve, and the baryonic
  Tully--Fisher relation `v^4 = G Mb a0` (`deep_radial_acceleration`,
  `circularSpeedSq_const`, `baryonic_tully_fisher`).
* An ambient isotropic density has no quadrupole
  (`isotropic_quadrupole_projection_zero`), and the tidal scale of the local
  dark density is below a thousandth of the Cassini quadrupole uncertainty
  (`localHaloTidal_below_cassini`).

What is not proved here: that the physical stress contraction is the total
modular charge (universal coupling is a premise field), that the anomalous
modular energy is localized on collars with a quotient-invariant receipt, the
size of the collar constant, the radial profile of the anomalous charge, and
that the recovery defect vanishes in any physical regime.  Those are the
open targets named in the dark-matter paper.
-/

namespace OPH.EinsteinBranch

open Filter
open scoped Topology BigOperators

noncomputable section

/-! ## Luminous and non-luminous modular charge -/

/-- A finite family of screen sources.  `charge i` is the rest-frame
modular-charge contribution of source `i` to the stress contraction;
`luminous i` records whether the source carries the electromagnetic readout. -/
structure SourceFamily (ι : Type) [Fintype ι] where
  charge : ι → ℝ
  luminous : ι → Bool

variable {ι : Type} [Fintype ι]

/-- Total modular charge of the family. -/
def totalStress (S : SourceFamily ι) : ℝ := ∑ i, S.charge i

/-- Modular charge carried by luminous sources. -/
def luminousStress (S : SourceFamily ι) : ℝ :=
  ∑ i ∈ Finset.univ.filter (fun i => S.luminous i = true), S.charge i

/-- Modular charge carried by non-luminous sources. -/
def darkStress (S : SourceFamily ι) : ℝ :=
  ∑ i ∈ Finset.univ.filter (fun i => S.luminous i = false), S.charge i

theorem totalStress_eq_luminous_add_dark (S : SourceFamily ι) :
    totalStress S = luminousStress S + darkStress S := by
  unfold totalStress luminousStress darkStress
  rw [← Finset.sum_filter_add_sum_filter_not Finset.univ
    (fun i => S.luminous i = true)]
  congr 1
  apply Finset.sum_congr _ (fun _ _ => rfl)
  ext i
  simp [Bool.not_eq_true]

/-- Universal coupling as a premise: the stress contraction entering the
rest-frame Einstein relation is the total modular charge of the family,
with no readout-dependent weight. -/
def UniversalCoupling (P : SmallBallPremises) (S : SourceFamily ι) : Prop :=
  P.stressContraction = totalStress S

/-- Under universal coupling the geometry responds to luminous and
non-luminous charge alike. -/
theorem geometry_responds_to_all_charge (P : SmallBallPremises)
    (S : SourceFamily ι) (h : UniversalCoupling P S) :
    P.geometryContraction =
      8 * Real.pi * P.G * (luminousStress S + darkStress S) := by
  rw [restFrameEinsteinRelation P, h, totalStress_eq_luminous_add_dark]

/-- The luminous-only Einstein relation holds exactly when the non-luminous
modular charge vanishes. -/
theorem luminousOnlyRelation_iff_darkStress_eq_zero (P : SmallBallPremises)
    (S : SourceFamily ι) (h : UniversalCoupling P S) :
    P.geometryContraction = 8 * Real.pi * P.G * luminousStress S ↔
      darkStress S = 0 := by
  rw [geometry_responds_to_all_charge P S h]
  have hpos : (0 : ℝ) < 8 * Real.pi * P.G := by
    have := Real.pi_pos
    have := P.G_pos
    positivity
  constructor
  · intro heq
    have : 8 * Real.pi * P.G * darkStress S = 0 := by linarith
    rcases mul_eq_zero.mp this with h0 | h0
    · exact absurd h0 (ne_of_gt hpos)
    · exact h0
  · intro h0
    rw [h0, add_zero]

/-- A geometric excess over the luminous prediction forces a non-luminous
source with nonzero modular charge. -/
theorem exists_dark_source_of_geometric_excess (P : SmallBallPremises)
    (S : SourceFamily ι) (h : UniversalCoupling P S)
    (hex : P.geometryContraction ≠ 8 * Real.pi * P.G * luminousStress S) :
    ∃ i, S.luminous i = false ∧ S.charge i ≠ 0 := by
  by_contra hnone
  push Not at hnone
  apply hex
  rw [luminousOnlyRelation_iff_darkStress_eq_zero P S h]
  unfold darkStress
  apply Finset.sum_eq_zero
  intro i hi
  exact hnone i (Finset.mem_filter.mp hi).2

/-- Nonnegative non-luminous charges give a nonnegative stress contraction.
Attraction additionally uses the active-pressure source and radial boundary conditions. -/
theorem darkStress_nonneg_of_charges_nonneg (S : SourceFamily ι)
    (h : ∀ i, S.luminous i = false → 0 ≤ S.charge i) :
    0 ≤ darkStress S := by
  unfold darkStress
  apply Finset.sum_nonneg
  intro i hi
  exact h i (Finset.mem_filter.mp hi).2

/-- Subtract two calibrated total-stress comparisons on the same tensor component.
The geometric inputs include their respective vacuum metric terms. -/
theorem overlap_response_difference_bound (geometry₀ geometry₁ ordinary overlap₀ overlap₁
    coupling error₀ error₁ : ℝ)
    (h₀ : |geometry₀ - coupling * (ordinary + overlap₀)| ≤ error₀)
    (h₁ : |geometry₁ - coupling * (ordinary + overlap₁)| ≤ error₁) :
    |(geometry₁ - geometry₀) - coupling * (overlap₁ - overlap₀)| ≤ error₀ + error₁ := by
  have identity : (geometry₁ - geometry₀) - coupling * (overlap₁ - overlap₀) =
      (geometry₁ - coupling * (ordinary + overlap₁)) -
        (geometry₀ - coupling * (ordinary + overlap₀)) := by ring
  rw [identity]
  calc
    _ ≤ |geometry₁ - coupling * (ordinary + overlap₁)| +
        |geometry₀ - coupling * (ordinary + overlap₀)| := abs_sub _ _
    _ ≤ error₁ + error₀ := add_le_add h₁ h₀
    _ = error₀ + error₁ := add_comm _ _

/-- In the independently established spherical Newton law, a larger enclosed
active mass gives a strictly more inward acceleration at the same measured radius. -/
theorem inward_acceleration_of_extra_mass (gain radius ordinary overlap₀ overlap₁
    acceleration₀ acceleration₁ : ℝ)
    (hgain : 0 < gain) (hradius : 0 < radius) (hmass : overlap₀ < overlap₁)
    (h₀ : acceleration₀ = -gain * (ordinary + overlap₀) / radius ^ 2)
    (h₁ : acceleration₁ = -gain * (ordinary + overlap₁) / radius ^ 2) :
    acceleration₁ < acceleration₀ := by
  rw [h₀, h₁]
  apply (div_lt_div_iff_of_pos_right (sq_pos_of_pos hradius)).2
  nlinarith

assert_no_sorry overlap_response_difference_bound
assert_no_sorry inward_acceleration_of_extra_mass
#print axioms overlap_response_difference_bound
#print axioms inward_acceleration_of_extra_mass

/-! ## The anomalous modular energy as a bounded source -/

/-- The finite-stage anomalous modular energy carried on an overlap collar,
with the controlled bound of the Einstein branch: `|E| ≤ C * eta`, where
`eta` is the collar recovery defect and `C` the collar constant. -/
structure AnomalyRemainder where
  ell : ℝ
  ell_pos : 0 < ell
  C : ℝ
  C_nonneg : 0 ≤ C
  eta : ℝ
  eta_nonneg : 0 ≤ eta
  anomalousEnergy : ℝ
  bound : |anomalousEnergy| ≤ C * eta

/-- Rest-frame anomalous stress: the small-ball kernel inverse applied to the
anomalous modular energy. -/
def anomalousStress (A : AnomalyRemainder) : ℝ :=
  15 / (8 * Real.pi ^ 2 * A.ell ^ 4) * A.anomalousEnergy

theorem smallBallKernelInverse_pos (A : AnomalyRemainder) :
    0 < 15 / (8 * Real.pi ^ 2 * A.ell ^ 4) := by
  have := Real.pi_pos
  have := A.ell_pos
  positivity

/-- The anomalous stress is bounded by the recovery defect. -/
theorem anomalousStress_abs_le (A : AnomalyRemainder) :
    |anomalousStress A| ≤ 15 * A.C * A.eta / (8 * Real.pi ^ 2 * A.ell ^ 4) := by
  unfold anomalousStress
  rw [abs_mul, abs_of_pos (smallBallKernelInverse_pos A)]
  have hk := smallBallKernelInverse_pos A
  calc 15 / (8 * Real.pi ^ 2 * A.ell ^ 4) * |A.anomalousEnergy|
      ≤ 15 / (8 * Real.pi ^ 2 * A.ell ^ 4) * (A.C * A.eta) :=
        mul_le_mul_of_nonneg_left A.bound (le_of_lt hk)
    _ = 15 * A.C * A.eta / (8 * Real.pi ^ 2 * A.ell ^ 4) := by ring

/-- Exact recovery switches the dark source off. -/
theorem anomalousStress_eq_zero_of_recovered (A : AnomalyRemainder)
    (h : A.eta = 0) : anomalousStress A = 0 := by
  have hb := A.bound
  rw [h, mul_zero] at hb
  have hE : A.anomalousEnergy = 0 := abs_nonpos_iff.mp hb
  unfold anomalousStress
  rw [hE, mul_zero]

/-- Screening interface: along a family with fixed radius and bounded collar
constant, the anomalous stress tends to zero whenever the recovery defect
does.  That the recovery defect vanishes in any physical regime is not
proved here. -/
theorem anomalousStress_tendsto_zero (A : ℕ → AnomalyRemainder) (ℓ Cmax : ℝ)
    (hℓ : ∀ n, (A n).ell = ℓ) (hC : ∀ n, (A n).C ≤ Cmax)
    (heta : Tendsto (fun n => (A n).eta) atTop (𝓝 0)) :
    Tendsto (fun n => anomalousStress (A n)) atTop (𝓝 0) := by
  have hℓpos : 0 < ℓ := by
    have := (A 0).ell_pos
    rwa [hℓ 0] at this
  have hCmax : 0 ≤ Cmax := le_trans (A 0).C_nonneg (hC 0)
  set k : ℝ := 15 / (8 * Real.pi ^ 2 * ℓ ^ 4) with hk
  have hkpos : 0 < k := by
    have := Real.pi_pos
    positivity
  -- squeeze: |stress n| ≤ k * Cmax * eta n → 0
  have hbound : ∀ n, |anomalousStress (A n)| ≤ k * Cmax * (A n).eta := by
    intro n
    have h1 := anomalousStress_abs_le (A n)
    rw [hℓ n] at h1
    calc |anomalousStress (A n)|
        ≤ 15 * (A n).C * (A n).eta / (8 * Real.pi ^ 2 * ℓ ^ 4) := h1
      _ = k * (A n).C * (A n).eta := by rw [hk]; ring
      _ ≤ k * Cmax * (A n).eta := by
          apply mul_le_mul_of_nonneg_right _ (A n).eta_nonneg
          exact mul_le_mul_of_nonneg_left (hC n) (le_of_lt hkpos)
  have hlim : Tendsto (fun n => k * Cmax * (A n).eta) atTop (𝓝 0) := by
    have := heta.const_mul (k * Cmax)
    simpa using this
  rw [tendsto_zero_iff_abs_tendsto_zero]
  refine squeeze_zero (fun n => abs_nonneg _) hbound hlim

/-- On one positive-radius family, including shrinking balls, the rest-frame
stress tends to `s` exactly when the energy residual divided by the fourth
power of the radius tends to zero. Setting `s = 0` tests screening. -/
theorem anomalousStress_tendsto_iff_normalized_residual (A : ℕ → AnomalyRemainder) (s : ℝ) :
    Tendsto (fun n => anomalousStress (A n)) atTop (𝓝 s) ↔
      Tendsto (fun n => ((A n).anomalousEnergy - (8 * Real.pi ^ 2 / 15) * (A n).ell ^ 4 * s) /
        (A n).ell ^ 4) atTop (𝓝 0) := by
  let c : ℝ := 8 * Real.pi ^ 2 / 15
  have hc : c ≠ 0 := by dsimp [c]; positivity
  have hscale (n : ℕ) :
      ((A n).anomalousEnergy - c * (A n).ell ^ 4 * s) / (A n).ell ^ 4 =
        c * (anomalousStress (A n) - s) := by
    dsimp [c, anomalousStress]
    field_simp [(A n).ell_pos.ne', Real.pi_ne_zero]
  change _ ↔ Tendsto (fun n => ((A n).anomalousEnergy - c * (A n).ell ^ 4 * s) /
    (A n).ell ^ 4) atTop (𝓝 0)
  simp_rw [hscale]
  constructor
  · intro h
    simpa using (h.sub (tendsto_const_nhds (x := s))).const_mul c
  · intro h
    simpa [← mul_assoc, hc] using (h.const_mul c⁻¹).add (tendsto_const_nhds (x := s))

/-! ## Cold scaling of a conserved comoving charge -/

/-- A conserved modular charge `Q` in a comoving cell whose physical volume
scales as `a ^ 3`. -/
structure ComovingCharge where
  Q : ℝ
  a : ℕ → ℝ
  a_pos : ∀ n, 0 < a n

/-- Physical charge density at step `n`. -/
def comovingDensity (X : ComovingCharge) (n : ℕ) : ℝ := X.Q / X.a n ^ 3

/-- Conserved charge dilutes as the inverse cube of the scale factor. -/
theorem comovingDensity_mul_scale_cubed (X : ComovingCharge) (n : ℕ) :
    comovingDensity X n * X.a n ^ 3 = X.Q := by
  unfold comovingDensity
  have h : X.a n ^ 3 ≠ 0 := pow_ne_zero 3 (ne_of_gt (X.a_pos n))
  exact div_mul_cancel₀ X.Q h

/-! ## Deep-regime profile of an anomalous density -/

/-- Deep-regime data: a baryonic mass `Mb`, the acceleration constant `a0`,
and Newton's constant `G`.  The profile below is the anomalous density whose
enclosed mass grows linearly with radius. -/
structure DeepProfile where
  G : ℝ
  G_pos : 0 < G
  a0 : ℝ
  a0_pos : 0 < a0
  Mb : ℝ
  Mb_pos : 0 < Mb

/-- Enclosed anomalous mass `M_A(r) = r sqrt(Mb a0 / G)`. -/
def enclosedMass (D : DeepProfile) (r : ℝ) : ℝ :=
  r * Real.sqrt (D.Mb * D.a0 / D.G)

/-- Anomalous density `rho_A(r) = sqrt(Mb a0 / G) / (4 pi r^2)`. -/
def anomalousDensity (D : DeepProfile) (r : ℝ) : ℝ :=
  Real.sqrt (D.Mb * D.a0 / D.G) / (4 * Real.pi * r ^ 2)

/-- The enclosed mass is the shell integral of the density: `M_A' = 4 pi r^2 rho_A`. -/
theorem enclosedMass_hasDerivAt (D : DeepProfile) (r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (enclosedMass D) (4 * Real.pi * r ^ 2 * anomalousDensity D r) r := by
  have h : HasDerivAt (enclosedMass D) (Real.sqrt (D.Mb * D.a0 / D.G)) r := by
    unfold enclosedMass
    simpa using (hasDerivAt_id r).mul_const (Real.sqrt (D.Mb * D.a0 / D.G))
  convert h using 1
  unfold anomalousDensity
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp

/-- Anomalous acceleration from the enclosed mass. -/
def anomalousAcceleration (D : DeepProfile) (r : ℝ) : ℝ :=
  D.G * enclosedMass D r / r ^ 2

/-- Baryonic Newtonian acceleration of the point mass. -/
def baryonicAcceleration (D : DeepProfile) (r : ℝ) : ℝ := D.G * D.Mb / r ^ 2

theorem sqrt_G_mul (D : DeepProfile) :
    D.G * Real.sqrt (D.Mb * D.a0 / D.G) = Real.sqrt (D.G * D.Mb * D.a0) := by
  have hG : 0 ≤ D.G := le_of_lt D.G_pos
  have hGne : D.G ≠ 0 := ne_of_gt D.G_pos
  calc D.G * Real.sqrt (D.Mb * D.a0 / D.G)
      = Real.sqrt (D.G ^ 2) * Real.sqrt (D.Mb * D.a0 / D.G) := by
        rw [Real.sqrt_sq hG]
    _ = Real.sqrt (D.G ^ 2 * (D.Mb * D.a0 / D.G)) := by
        rw [Real.sqrt_mul (sq_nonneg _)]
    _ = Real.sqrt (D.G * D.Mb * D.a0) := by
        congr 1
        field_simp

/-- The linear profile gives the deep law `a_A = sqrt(G Mb a0) / r`. -/
theorem anomalousAcceleration_eq (D : DeepProfile) (r : ℝ) (hr : 0 < r) :
    anomalousAcceleration D r = Real.sqrt (D.G * D.Mb * D.a0) / r := by
  unfold anomalousAcceleration enclosedMass
  rw [← sqrt_G_mul D]
  have hrne : r ≠ 0 := ne_of_gt hr
  field_simp

/-- Deep radial-acceleration relation: `a_A = sqrt(a_b a0)`. -/
theorem deep_radial_acceleration (D : DeepProfile) (r : ℝ) (hr : 0 < r) :
    anomalousAcceleration D r = Real.sqrt (baryonicAcceleration D r * D.a0) := by
  rw [anomalousAcceleration_eq D r hr]
  unfold baryonicAcceleration
  have hrne : r ≠ 0 := ne_of_gt hr
  have h2 : (0 : ℝ) ≤ r ^ 2 := sq_nonneg r
  rw [show D.G * D.Mb / r ^ 2 * D.a0 = (D.G * D.Mb * D.a0) / r ^ 2 by ring,
    Real.sqrt_div' _ h2, Real.sqrt_sq (le_of_lt hr)]

/-- Squared circular speed supported by the anomalous acceleration. -/
def circularSpeedSq (D : DeepProfile) (r : ℝ) : ℝ := anomalousAcceleration D r * r

/-- Flat rotation curve: the anomalous circular speed is radius independent. -/
theorem circularSpeedSq_const (D : DeepProfile) (r : ℝ) (hr : 0 < r) :
    circularSpeedSq D r = Real.sqrt (D.G * D.Mb * D.a0) := by
  unfold circularSpeedSq
  rw [anomalousAcceleration_eq D r hr]
  have hrne : r ≠ 0 := ne_of_gt hr
  field_simp

/-- Baryonic Tully--Fisher relation: `v^4 = G Mb a0`. -/
theorem baryonic_tully_fisher (D : DeepProfile) (r : ℝ) (hr : 0 < r) :
    (circularSpeedSq D r) ^ 2 = D.G * D.Mb * D.a0 := by
  rw [circularSpeedSq_const D r hr]
  have hnn : 0 ≤ D.G * D.Mb * D.a0 := by
    have := D.G_pos; have := D.Mb_pos; have := D.a0_pos
    positivity
  exact Real.sq_sqrt hnn

/-! ## Solar-System footprint of an ambient isotropic density -/

/-- An isotropic potential has no quadrupole: the Legendre `P2` weight
`mu^2 - 1/3` integrates to zero over the sphere. -/
theorem isotropic_quadrupole_projection_zero :
    ∫ μ in (-1 : ℝ)..1, (μ ^ 2 - 1 / 3) = 0 := by
  have h2 : IntervalIntegrable (fun μ : ℝ => μ ^ 2) MeasureTheory.volume (-1) 1 :=
    (by fun_prop : Continuous (fun μ : ℝ => μ ^ 2)).intervalIntegrable _ _
  have hc : IntervalIntegrable (fun _ : ℝ => (1 / 3 : ℝ)) MeasureTheory.volume (-1) 1 :=
    intervalIntegrable_const
  rw [intervalIntegral.integral_sub h2 hc, integral_pow, intervalIntegral.integral_const]
  norm_num

/-- The tidal scale `4 pi G rho / 3` of the local dark density
(`rho = 6.8e-22 kg m^-3`) is below one thousandth of the Cassini
quadrupole uncertainty `1.8e-27 s^-2`. -/
theorem localHaloTidal_below_cassini :
    4 * Real.pi * (6.6743e-11 : ℝ) * (6.8e-22 : ℝ) / 3 < (1.8e-27 : ℝ) / 1000 := by
  have hpi : Real.pi < 4 := Real.pi_lt_four
  have hpos : (0 : ℝ) < 6.6743e-11 * 6.8e-22 := by norm_num
  calc 4 * Real.pi * (6.6743e-11 : ℝ) * (6.8e-22 : ℝ) / 3
      = Real.pi * (4 * (6.6743e-11 * 6.8e-22) / 3) := by ring
    _ < 4 * (4 * (6.6743e-11 * 6.8e-22) / 3) := by
        apply mul_lt_mul_of_pos_right hpi
        positivity
    _ < (1.8e-27 : ℝ) / 1000 := by norm_num

/-! ## Per-theorem axiom audit -/

/-- A box of distance shapes on the nonpositive side of a separating contrast
cannot meet a covariance ellipsoid whose entire contrast interval is positive,
at any nonnegative ruler scale. If the covariance is L Lᵀ, w is Lᵀ applied to
the contrast and e is the whitened residual. -/
theorem free_ruler_contrast_exclusion {n : ℕ} (w e : Fin n → ℝ)
    (center shape scale cutoff : ℝ)
    (hrecord : scale * shape = center + ∑ i, w i * e i)
    (hshape : shape ≤ 0) (hscale : 0 ≤ scale) (hcenter : 0 < center)
    (hsize : ∑ i, (e i)^2 ≤ cutoff)
    (hgap : cutoff * (∑ i, (w i)^2) < center^2) : False := by
  have hc := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ w e
  have hw : 0 ≤ ∑ i, (w i)^2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hb := mul_le_mul_of_nonneg_left hsize hw
  have hnegative := mul_nonpos_of_nonneg_of_nonpos hscale hshape
  have hfar : center ≤ -(∑ i, w i * e i) := by linarith
  have hs := pow_le_pow_left₀ hcenter.le hfar 2
  rw [neg_sq] at hs
  nlinarith

assert_no_sorry free_ruler_contrast_exclusion
#print axioms free_ruler_contrast_exclusion
#print axioms totalStress_eq_luminous_add_dark
#print axioms geometry_responds_to_all_charge
#print axioms luminousOnlyRelation_iff_darkStress_eq_zero
#print axioms exists_dark_source_of_geometric_excess
#print axioms darkStress_nonneg_of_charges_nonneg
#print axioms anomalousStress_abs_le
#print axioms anomalousStress_eq_zero_of_recovered
#print axioms anomalousStress_tendsto_zero
#print axioms anomalousStress_tendsto_iff_normalized_residual
#print axioms comovingDensity_mul_scale_cubed
#print axioms enclosedMass_hasDerivAt
#print axioms deep_radial_acceleration
#print axioms baryonic_tully_fisher
#print axioms isotropic_quadrupole_projection_zero
#print axioms localHaloTidal_below_cassini

end

end OPH.EinsteinBranch
