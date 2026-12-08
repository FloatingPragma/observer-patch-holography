import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Static scalar readout from five timelike contractions

WHAT IS PROVED.  For a form `X` in an orthonormal tetrad of signature
`(-,+,+,+)` the static trace-reversed scalar is
`staticScalar X = (X 0 0 + X 1 1 + X 2 2 + X 3 3) / 2`.  Write
`q r = X (u r, u r)` for the contraction with a future unit timelike vector
`u r`.

* Five directions suffice.  With the rest vector and four boosts of Lorentz
  factor `2` along the vertices of a tetrahedron,
  `staticScalar X = (q 1 + q 2 + q 3 + q 4) / 8 - 3 / 2 * q 0` for every form
  (`decoder_charges`).  Symmetry of `X` is not needed.
* Error amplification `2`.  If `|q r| ≤ ε` on the five probes then
  `|staticScalar X| ≤ 2 * ε` (`decoder_bound`, `static_scalar_bound`).  Separate
  allowances give `3 / 2 * δ 0 + (δ 1 + δ 2 + δ 3 + δ 4) / 8`
  (`decoder_bound_weighted`).  The symmetric form `diag(-1, 5/3, 5/3, 5/3)` has
  contractions `-1, 1, 1, 1, 1` and static scalar `2` (`decoder_bound_sharp`).
* Small-ball bound.  The bulk, area and stationarity bounds of
  `Quantitative.small_ball_tensor_bound`, read in the five directions, give
  `|staticScalar (residual G T Λ η)| ≤ 2 * ((eb + η * ea + es) / (η * coefficient ℓ))`
  (`small_ball_scalar_bound`).
* Optimality under a boost cap `c > 1`, the square of the largest admitted
  Lorentz factor.  The weights of an exact linear decoder on unit timelike
  probes with time components `γ` satisfy `∑ w γ² = 1/2`, `∑ w (γ² - 1) = 3/2`
  and `∑ w = -1` (`exact_decoder_moments`).  If every `γ²` is at most `c` then
  `1 + 3 / (c - 1) ≤ ∑ |w|` (`boost_capped_lower_bound`,
  `exact_decoder_weight_bound`).  For `c = 4` the bound is `2`
  (`boost_two_lower_bound`), which the tetrahedral weights attain
  (`tetrahedral_attains`); the tetrahedral family attains the bound at every
  cap (`general_cap_attained`).  One witness form covers every reading scheme:
  `diag(-1, x, x, x)` with `x = (c + 1) / (c - 1)` has contraction of absolute
  value at most `1` in every admitted direction and static scalar
  `1 + 3 / (c - 1)` (`cap_witness`, `cap_witness_two`).
* Five directions are necessary.  No weights on four or fewer unit timelike
  probes decode the static scalar of every symmetric form (`five_is_minimal`).
* Comparisons.  The rest vector with the six axial boosts of Lorentz factor
  `5/3` gives the factor `43/16`, attained on `diag(-1, 17/8, 17/8, 17/8)`
  (`decoder7_charges`, `decoder7_bound`, `decoder7_bound_sharp`).  That form is
  the witness for the cap `25/9` (`sharpForm7_eq_capForm`).  Entries within `m`
  give a static scalar within `2 * m` (`componentwise_scalar_bound`), so the
  ten-probe entry bound `17/8 * ε` gives `17/4 * ε` (`ten_probe_scalar_bound`).
* Radial arithmetic.  A source profile with `|ρ s| ≤ 2 * ε` on `[0, R]` has
  `|∫ s in 0..R, ρ s * s ^ 2| / r ^ 2 ≤ 2 * ε * R ^ 3 / (3 * r ^ 2)`
  (`interior_acceleration_error`).

USE.  The static scalar of the residual `G + Λ η - (2π/η) T` is the time-time
component of its trace reversal.  In a static weak-field reading it is the
source error of the potential that observers at rest infer from their clock
rates and from the motion of released probes.  `QuantitativeSmallBall` bounds
every entry of the residual from ten directions.  The static source needs one
scalar, and five directions bound it with the factor `2`.  The cap witness
shows that contractions with Lorentz factors at most `2` certify no smaller
factor.  `interior_acceleration_error` carries a bound on the source scalar
inside radius `R` to the radial integral that gives the acceleration reading
at radius `r`.

DECLARED INPUTS.  The forms, the contractions, the entropy and area readings
`s r` and `a r`, their allowances, the gain `η`, the radius `ℓ` and the source
profile `ρ` enter as real data.  The module proves algebra and one integral
estimate.  It does not establish that a physical record satisfies the
hypotheses, and it constructs no regional entropy, area reading or metric.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace OPH.EinsteinBranch.StaticScalar

noncomputable section

/-! ## The static scalar and the five probes -/

/-- The static trace-reversed scalar of a form in an orthonormal tetrad of
signature `(-,+,+,+)`.  It is the time-time component of the trace reversal
`X - (1/2) * tr(X) * η`, written out as `(X 0 0 + X 1 1 + X 2 2 + X 3 3) / 2`. -/
def staticScalar (B : Mat 3) : ℝ := (B 0 0 + B 1 1 + B 2 2 + B 3 3) / 2

/-- The rest vector and four boosts of Lorentz factor `2` whose spatial parts
point to the vertices of a tetrahedron. -/
def probes : Fin 5 → V 3 :=
  ![![1, 0, 0, 0],
    ![2, 1, 1, 1], ![2, 1, -1, -1],
    ![2, -1, 1, -1], ![2, -1, -1, 1]]

/-- Each of the five probes is a future unit timelike vector. -/
theorem probes_unit_future (r : Fin 5) :
    quadOf (eta 3) (probes r) = -1 ∧ 0 < probes r 0 := by
  fin_cases r <;>
    norm_num [probes, quadOf, bilinOf, eta, Fin.sum_univ_succ]

/-- The linear decoder of the static scalar from the five contractions. -/
def decoder (q : Fin 5 → ℝ) : ℝ := (q 1 + q 2 + q 3 + q 4) / 8 - 3 / 2 * q 0

/-- The sixteen terms of a quadratic form in four dimensions. -/
theorem quadOf_expand (B : Mat 3) (u : V 3) :
    quadOf B u =
      B 0 0 * u 0 * u 0 + B 0 1 * u 0 * u 1 + B 0 2 * u 0 * u 2 + B 0 3 * u 0 * u 3 +
      (B 1 0 * u 1 * u 0 + B 1 1 * u 1 * u 1 + B 1 2 * u 1 * u 2 + B 1 3 * u 1 * u 3) +
      (B 2 0 * u 2 * u 0 + B 2 1 * u 2 * u 1 + B 2 2 * u 2 * u 2 + B 2 3 * u 2 * u 3) +
      (B 3 0 * u 3 * u 0 + B 3 1 * u 3 * u 1 + B 3 2 * u 3 * u 2 + B 3 3 * u 3 * u 3) := by
  show ∑ i : Fin 4, ∑ j : Fin 4, B i j * u i * u j = _
  simp only [Fin.sum_univ_four]

/-- **Exact five-direction readout.**  The decoder applied to the five
contractions of a form returns its static scalar.  The mixed and off-diagonal
terms cancel over the four boosts, so the identity holds without a symmetry
hypothesis. -/
theorem decoder_charges (B : Mat 3) :
    decoder (fun r => quadOf B (probes r)) = staticScalar B := by
  simp [decoder, staticScalar, probes, quadOf_expand]
  ring

/-- With a separate allowance `δ r` for each contraction the decoded scalar is
within `3 / 2 * δ 0 + (δ 1 + δ 2 + δ 3 + δ 4) / 8` of zero. -/
theorem decoder_bound_weighted (q δ : Fin 5 → ℝ) (hq : ∀ r, |q r| ≤ δ r) :
    |decoder q| ≤ 3 / 2 * δ 0 + (δ 1 + δ 2 + δ 3 + δ 4) / 8 := by
  obtain ⟨l0, u0⟩ := abs_le.mp (hq 0)
  obtain ⟨l1, u1⟩ := abs_le.mp (hq 1)
  obtain ⟨l2, u2⟩ := abs_le.mp (hq 2)
  obtain ⟨l3, u3⟩ := abs_le.mp (hq 3)
  obtain ⟨l4, u4⟩ := abs_le.mp (hq 4)
  unfold decoder
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- **Error amplification two.**  Five contractions within `ε` of zero give a
decoded scalar within `2 * ε` of zero. -/
theorem decoder_bound (q : Fin 5 → ℝ) (ε : ℝ) (hq : ∀ r, |q r| ≤ ε) :
    |decoder q| ≤ 2 * ε :=
  calc |decoder q| ≤ 3 / 2 * ε + (ε + ε + ε + ε) / 8 :=
        decoder_bound_weighted q (fun _ => ε) hq
    _ = 2 * ε := by ring

/-- The symmetric form `diag(-1, 5/3, 5/3, 5/3)`. -/
def sharpForm : Mat 3 :=
  ![![-1, 0, 0, 0],
    ![0, 5 / 3, 0, 0],
    ![0, 0, 5 / 3, 0],
    ![0, 0, 0, 5 / 3]]

/-- The form `diag(-1, 5/3, 5/3, 5/3)` is symmetric. -/
theorem sharpForm_symm : ∀ i j, sharpForm i j = sharpForm j i := by
  intro i j
  fin_cases i <;> fin_cases j <;> rfl

/-- **The factor two is attained.**  The symmetric form
`diag(-1, 5/3, 5/3, 5/3)` has contractions `-1, 1, 1, 1, 1` on the five probes,
each of absolute value `1`, and static scalar `2`. -/
theorem decoder_bound_sharp :
    (∀ i j, sharpForm i j = sharpForm j i) ∧
      (fun r => quadOf sharpForm (probes r)) = ![-1, 1, 1, 1, 1] ∧
      (∀ r, |quadOf sharpForm (probes r)| = 1) ∧
      staticScalar sharpForm = 2 := by
  refine ⟨sharpForm_symm, ?_, ?_, ?_⟩
  · funext r
    fin_cases r <;>
      norm_num [sharpForm, probes, quadOf, bilinOf, Fin.sum_univ_succ]
  · intro r
    fin_cases r <;>
      norm_num [sharpForm, probes, quadOf, bilinOf, Fin.sum_univ_succ]
  · show ((-1 : ℝ) + 5 / 3 + 5 / 3 + 5 / 3) / 2 = 2
    norm_num

/-- A form whose five contractions are within `ε` of zero has static scalar
within `2 * ε` of zero.  This is the analogue of `Quantitative.tensor_bound`
for the one scalar.  It uses no symmetry hypothesis. -/
theorem static_scalar_bound (B : Mat 3) (ε : ℝ)
    (hq : ∀ r, |quadOf B (probes r)| ≤ ε) : |staticScalar B| ≤ 2 * ε := by
  rw [← decoder_charges B]
  exact decoder_bound _ ε hq

/-! ## The small-ball bound -/

/-- The contraction of the Einstein residual with a unit timelike vector.
`Quantitative.residual_charge` states this identity for the ten probes of that
module. -/
theorem residual_charge_unit (G T : Mat 3) (Λ η : ℝ) (u : V 3)
    (hu : quadOf (eta 3) u = -1) :
    quadOf (Quantitative.residual G T Λ η) u =
      quadOf G u - Λ - (2 * Real.pi / η) * quadOf T u := by
  have he : (fun i j => G i j + Λ * eta 3 i j) =
      fun i j => G i j - (-Λ) * eta 3 i j := by
    funext i j; ring
  unfold Quantitative.residual
  rw [quadOf_sub_smul, he, quadOf_sub_smul, hu]
  ring

/-- The static scalar of the residual `G + Λ η - (2π/η) T` is
`staticScalar G + Λ - (2π/η) * staticScalar T`. -/
theorem staticScalar_residual (G T : Mat 3) (Λ η : ℝ) :
    staticScalar (Quantitative.residual G T Λ η) =
      staticScalar G + Λ - (2 * Real.pi / η) * staticScalar T := by
  have e0 : eta 3 0 0 = -1 := eta_zero_zero
  have e1 : eta 3 1 1 = 1 := eta_diag_spatial (by decide)
  have e2 : eta 3 2 2 = 1 := eta_diag_spatial (by decide)
  have e3 : eta 3 3 3 = 1 := eta_diag_spatial (by decide)
  simp only [staticScalar, Quantitative.residual, e0, e1, e2, e3]
  ring

/-- **Small-ball bound on the static scalar.**  One common entropy and area
family, read in the five directions with bulk allowance `eb`, area allowance
`ea` and stationarity allowance `es`, bounds the static scalar of the residual
by twice the per-direction bound.  The three bounds are those of
`Quantitative.small_ball_tensor_bound` on five directions.  Symmetry of `G` and
`T` and the sign of the allowances are not used. -/
theorem small_ball_scalar_bound (G T : Mat 3)
    (s a : Fin 5 → ℝ) (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ r, |s r - 2 * Real.pi * Quantitative.coefficient ℓ * quadOf T (probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ * (quadOf G (probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es) :
    |staticScalar (Quantitative.residual G T Λ η)| ≤
      2 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) := by
  apply static_scalar_bound
  intro r
  rw [residual_charge_unit G T Λ η (probes r) (probes_unit_future r).1]
  exact Quantitative.residual_bound (s r) (a r) (quadOf G (probes r))
    (quadOf T (probes r)) Λ η ℓ eb ea es hη hℓ (hb r) (ha r) (hs r)

/-! ## Moments of an exact decoder -/

/-- The form with the single nonzero entry `X 0 0 = 1`. -/
def timeForm : Mat 3 :=
  ![![1, 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0]]

/-- The spatial identity `diag(0, 1, 1, 1)`. -/
def spaceForm : Mat 3 :=
  ![![0, 0, 0, 0], ![0, 1, 0, 0], ![0, 0, 1, 0], ![0, 0, 0, 1]]

/-- The form with the single nonzero entry `X 0 0 = 1` is symmetric. -/
theorem timeForm_symm : ∀ i j, timeForm i j = timeForm j i := by
  intro i j
  fin_cases i <;> fin_cases j <;> rfl

/-- The spatial identity is symmetric. -/
theorem spaceForm_symm : ∀ i j, spaceForm i j = spaceForm j i := by
  intro i j
  fin_cases i <;> fin_cases j <;> rfl

/-- The contraction of the time form with `u` is the squared time component of
`u`. -/
theorem quadOf_timeForm (u : V 3) : quadOf timeForm u = (u 0) ^ 2 := by
  rw [quadOf_expand]
  simp [timeForm]
  ring

/-- The contraction of the spatial identity with `u` is the squared spatial
length of `u`. -/
theorem quadOf_spaceForm (u : V 3) :
    quadOf spaceForm u = (u 1) ^ 2 + (u 2) ^ 2 + (u 3) ^ 2 := by
  rw [quadOf_expand]
  simp [spaceForm]
  ring

/-- The Minkowski quadratic form in components. -/
theorem quadOf_eta (u : V 3) :
    quadOf (eta 3) u = -(u 0) ^ 2 + (u 1) ^ 2 + (u 2) ^ 2 + (u 3) ^ 2 := by
  rw [quadOf_expand]
  simp [eta]
  ring

/-- The unit condition `γ² - |v|² = 1` of a unit timelike vector. -/
theorem unit_time_sq (u : V 3) (hu : quadOf (eta 3) u = -1) :
    (u 1) ^ 2 + (u 2) ^ 2 + (u 3) ^ 2 = (u 0) ^ 2 - 1 := by
  rw [quadOf_eta] at hu
  linarith

/-- The squared time component of a unit timelike vector is at least `1`. -/
theorem one_le_time_sq (u : V 3) (hu : quadOf (eta 3) u = -1) : 1 ≤ (u 0) ^ 2 := by
  have h := unit_time_sq u hu
  nlinarith [sq_nonneg (u 1), sq_nonneg (u 2), sq_nonneg (u 3)]

/-- **Moments of an exact decoder.**  Let `w` weight finitely many unit timelike
probes `u j` with time components `γ j = u j 0`, and suppose the weighted
contractions return the static scalar of every symmetric form.  The test forms
`timeForm` and `spaceForm` give `∑ w γ² = 1/2` and `∑ w (γ² - 1) = 3/2`, hence
`∑ w = -1`. -/
theorem exact_decoder_moments {ι : Type*} [Fintype ι] (w : ι → ℝ) (u : ι → V 3)
    (hu : ∀ j, quadOf (eta 3) (u j) = -1)
    (hexact : ∀ B : Mat 3, (∀ i j, B i j = B j i) →
      ∑ j, w j * quadOf B (u j) = staticScalar B) :
    ∑ j, w j * (u j 0) ^ 2 = 1 / 2 ∧
      ∑ j, w j * ((u j 0) ^ 2 - 1) = 3 / 2 ∧
      ∑ j, w j = -1 := by
  have h1 : ∑ j, w j * (u j 0) ^ 2 = 1 / 2 := by
    have h := hexact timeForm timeForm_symm
    simp only [quadOf_timeForm] at h
    rw [h]
    show ((1 : ℝ) + 0 + 0 + 0) / 2 = 1 / 2
    norm_num
  have h2 : ∑ j, w j * ((u j 0) ^ 2 - 1) = 3 / 2 := by
    have h := hexact spaceForm spaceForm_symm
    have hc : ∀ j, w j * quadOf spaceForm (u j) = w j * ((u j 0) ^ 2 - 1) := fun j => by
      rw [quadOf_spaceForm, unit_time_sq (u j) (hu j)]
    simp only [hc] at h
    rw [h]
    show ((0 : ℝ) + 1 + 1 + 1) / 2 = 3 / 2
    norm_num
  refine ⟨h1, h2, ?_⟩
  have h3 : ∑ j, w j * ((u j 0) ^ 2 - 1) = ∑ j, w j * (u j 0) ^ 2 - ∑ j, w j := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  linarith

/-! ## Optimality under a boost cap -/

/-- **Weight bound under a boost cap.**  Let `c > 1` and `1 ≤ g j ≤ c`, and let
the weights have the two moments of an exact decoder.  Then
`1 + 3 / (c - 1) ≤ ∑ |w j|`.  Here `g j` stands for the squared Lorentz factor
of probe `j` and `c` for the square of the largest admitted Lorentz factor. -/
theorem boost_capped_lower_bound {ι : Type*} [Fintype ι] (w g : ι → ℝ) (c : ℝ)
    (hc : 1 < c) (hg1 : ∀ j, 1 ≤ g j) (hgc : ∀ j, g j ≤ c)
    (h1 : ∑ j, w j * g j = 1 / 2) (h2 : ∑ j, w j * (g j - 1) = 3 / 2) :
    1 + 3 / (c - 1) ≤ ∑ j, |w j| := by
  have hsum : ∑ j, w j = -1 := by
    have h3 : ∑ j, w j * (g j - 1) = ∑ j, w j * g j - ∑ j, w j := by
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by ring
    linarith
  have hterm : ∀ j, w j * g j ≤ (c + 1) / 2 * w j + (c - 1) / 2 * |w j| := by
    intro j
    rcases le_total 0 (w j) with hw | hw
    · rw [abs_of_nonneg hw]
      linarith [mul_le_mul_of_nonneg_left (hgc j) hw]
    · rw [abs_of_nonpos hw]
      linarith [mul_le_mul_of_nonpos_left (hg1 j) hw]
  have hle : ∑ j, w j * g j ≤ (c + 1) / 2 * ∑ j, w j + (c - 1) / 2 * ∑ j, |w j| := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun j _ => hterm j
  rw [h1, hsum] at hle
  have hc1 : 0 < c - 1 := by linarith
  have h3 : 3 / (c - 1) ≤ ∑ j, |w j| - 1 := by
    rw [div_le_iff₀ hc1]
    linarith
  linarith

/-- Every exact linear decoder on unit timelike probes with squared Lorentz
factors at most `c` has absolute weight sum at least `1 + 3 / (c - 1)`. -/
theorem exact_decoder_weight_bound {ι : Type*} [Fintype ι] (w : ι → ℝ) (u : ι → V 3)
    (c : ℝ) (hc : 1 < c) (hu : ∀ j, quadOf (eta 3) (u j) = -1)
    (hcap : ∀ j, (u j 0) ^ 2 ≤ c)
    (hexact : ∀ B : Mat 3, (∀ i j, B i j = B j i) →
      ∑ j, w j * quadOf B (u j) = staticScalar B) :
    1 + 3 / (c - 1) ≤ ∑ j, |w j| := by
  obtain ⟨h1, h2, -⟩ := exact_decoder_moments w u hu hexact
  exact boost_capped_lower_bound w (fun j => (u j 0) ^ 2) c hc
    (fun j => one_le_time_sq (u j) (hu j)) hcap h1 h2

/-- The cap `c = 4`, Lorentz factors at most `2`: the absolute weight sum is at
least `2`. -/
theorem boost_two_lower_bound {ι : Type*} [Fintype ι] (w g : ι → ℝ)
    (hg1 : ∀ j, 1 ≤ g j) (hg4 : ∀ j, g j ≤ 4)
    (h1 : ∑ j, w j * g j = 1 / 2) (h2 : ∑ j, w j * (g j - 1) = 3 / 2) :
    2 ≤ ∑ j, |w j| := by
  have h := boost_capped_lower_bound w g 4 (by norm_num) hg1 hg4 h1 h2
  norm_num at h
  exact h

/-- The weights of `decoder`. -/
def weights : Fin 5 → ℝ := ![-3 / 2, 1 / 8, 1 / 8, 1 / 8, 1 / 8]

/-- The decoder is the weighted sum of the five contractions. -/
theorem decoder_eq_weighted_sum (q : Fin 5 → ℝ) : decoder q = ∑ r, weights r * q r := by
  rw [Fin.sum_univ_five]
  simp [decoder, weights]
  ring

/-- **The tetrahedral decoder attains the bound for Lorentz factor two.**  The
weights `(-3/2, 1/8, 1/8, 1/8, 1/8)` decode every form exactly and have absolute
sum `2`, and the probes have squared Lorentz factor at most `4`. -/
theorem tetrahedral_attains :
    (∀ B : Mat 3, ∑ r, weights r * quadOf B (probes r) = staticScalar B) ∧
      ∑ r, |weights r| = 2 ∧ ∀ r, (probes r 0) ^ 2 ≤ 4 := by
  refine ⟨fun B => ?_, ?_, ?_⟩
  · rw [← decoder_charges B, decoder_eq_weighted_sum]
  · norm_num [weights, Fin.sum_univ_succ]
  · intro r
    fin_cases r <;> norm_num [probes]

/-- Weight on each of the four boosted probes of the tetrahedral family with
Lorentz factor `γ`. -/
def boostedWeight (γ : ℝ) : ℝ := 3 / (8 * (γ ^ 2 - 1))

/-- Weight on the rest probe of the tetrahedral family with Lorentz factor
`γ`. -/
def restWeight (γ : ℝ) : ℝ := 1 / 2 - 4 * boostedWeight γ * γ ^ 2

/-- **The bound is attained at every cap.**  For `γ > 1` the tetrahedral
weights satisfy the two moment equations and have absolute sum
`1 + 3 / (γ² - 1)`, the lower bound of `boost_capped_lower_bound` at `c = γ²`.
The statement concerns the weights alone. -/
theorem general_cap_attained (γ : ℝ) (hγ : 1 < γ) :
    4 * boostedWeight γ * γ ^ 2 + restWeight γ = 1 / 2 ∧
      4 * boostedWeight γ * (γ ^ 2 - 1) = 3 / 2 ∧
      4 * boostedWeight γ + |restWeight γ| = 1 + 3 / (γ ^ 2 - 1) := by
  have hg : 0 < γ ^ 2 - 1 := by nlinarith
  have hw : boostedWeight γ * (γ ^ 2 - 1) = 3 / 8 := by
    unfold boostedWeight
    rw [div_mul_eq_mul_div, div_eq_iff (mul_ne_zero (by norm_num) hg.ne')]
    ring
  have ha : 0 < boostedWeight γ := div_pos (by norm_num) (mul_pos (by norm_num) hg)
  have h8 : 3 / (γ ^ 2 - 1) = 8 * boostedWeight γ := by
    rw [div_eq_iff hg.ne']
    linear_combination (-8 : ℝ) * hw
  have hneg : restWeight γ < 0 := by
    unfold restWeight
    nlinarith
  refine ⟨by unfold restWeight; ring, by linear_combination 4 * hw, ?_⟩
  rw [abs_of_neg hneg, h8]
  unfold restWeight
  linear_combination 4 * hw

/-! ## One witness form for every reading scheme -/

/-- The witness form `diag(-1, x, x, x)` with `x = (c + 1) / (c - 1)`. -/
def capForm (c : ℝ) : Mat 3 :=
  ![![-1, 0, 0, 0],
    ![0, (c + 1) / (c - 1), 0, 0],
    ![0, 0, (c + 1) / (c - 1), 0],
    ![0, 0, 0, (c + 1) / (c - 1)]]

/-- The witness form is symmetric. -/
theorem capForm_symm (c : ℝ) : ∀ i j, capForm c i j = capForm c j i := by
  intro i j
  fin_cases i <;> fin_cases j <;> rfl

/-- The contraction of the witness form with `u`, in components. -/
theorem quadOf_capForm (c : ℝ) (u : V 3) :
    quadOf (capForm c) u =
      -(u 0) ^ 2 + (c + 1) / (c - 1) * ((u 1) ^ 2 + (u 2) ^ 2 + (u 3) ^ 2) := by
  rw [quadOf_expand]
  simp [capForm]
  ring

/-- The arithmetic of the witness.  With `x * (c - 1) = c + 1` the value
`-g + x * (g - 1)` runs from `-1` at `g = 1` to `1` at `g = c`. -/
theorem cap_contraction_interval (c g x : ℝ) (hc : 1 < c) (hx : x * (c - 1) = c + 1)
    (hg1 : 1 ≤ g) (hgc : g ≤ c) : |-g + x * (g - 1)| ≤ 1 := by
  have hc1 : 0 < c - 1 := by linarith
  have hx1 : 1 ≤ x := by nlinarith
  rw [abs_le]
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hx1) (sub_nonneg.mpr hg1)]
  · nlinarith [mul_le_mul_of_nonneg_left hgc (sub_nonneg.mpr hx1)]

/-- **One witness for every reading scheme.**  Let `c > 1` cap the squared
Lorentz factor.  The symmetric form `diag(-1, x, x, x)` with
`x = (c + 1) / (c - 1)` has contraction of absolute value at most `1` with every
unit timelike vector whose squared time component is at most `c`, and its
static scalar is `1 + 3 / (c - 1)`.  A residual whose contraction is within the
allowance in every admitted direction, in any number of directions, can
therefore have static scalar `1 + 3 / (c - 1)` times the allowance.  No reading
of contractions with Lorentz factors at most `√c`, linear or nonlinear,
certifies a smaller bound. -/
theorem cap_witness (c : ℝ) (hc : 1 < c) :
    (∀ i j, capForm c i j = capForm c j i) ∧
      (∀ u : V 3, quadOf (eta 3) u = -1 → (u 0) ^ 2 ≤ c →
        |quadOf (capForm c) u| ≤ 1) ∧
      staticScalar (capForm c) = 1 + 3 / (c - 1) := by
  have hc1 : 0 < c - 1 := by linarith
  refine ⟨capForm_symm c, ?_, ?_⟩
  · intro u hu hcap
    rw [quadOf_capForm, unit_time_sq u hu]
    exact cap_contraction_interval c ((u 0) ^ 2) ((c + 1) / (c - 1)) hc
      (div_mul_cancel₀ (c + 1) hc1.ne') (one_le_time_sq u hu) hcap
  · have hx : (c + 1) / (c - 1) = 1 + 2 / (c - 1) := by
      rw [show c + 1 = (c - 1) + 2 by ring, add_div, div_self hc1.ne']
    have hs : staticScalar (capForm c) =
        (-1 + (c + 1) / (c - 1) + (c + 1) / (c - 1) + (c + 1) / (c - 1)) / 2 := rfl
    rw [hs, hx]
    ring

/-- The cap `c = 4`, Lorentz factors at most `2`.  The witness is
`diag(-1, 5/3, 5/3, 5/3)`, the form of `decoder_bound_sharp`, with static
scalar `2`. -/
theorem cap_witness_two :
    capForm 4 = sharpForm ∧
      (∀ u : V 3, quadOf (eta 3) u = -1 → (u 0) ^ 2 ≤ 4 →
        |quadOf sharpForm u| ≤ 1) ∧
      staticScalar sharpForm = 2 := by
  have h4 : capForm 4 = sharpForm := by
    funext i j
    fin_cases i <;> fin_cases j <;> norm_num [capForm, sharpForm]
  obtain ⟨-, hw, hs⟩ := cap_witness 4 (by norm_num)
  rw [h4] at hw hs
  exact ⟨h4, hw, by rw [hs]; norm_num⟩

/-! ## Seven-direction comparison -/

/-- The rest vector and the six axial boosts of Lorentz factor `5/3`. -/
def probes7 : Fin 7 → V 3 :=
  ![![1, 0, 0, 0],
    ![5 / 3, 4 / 3, 0, 0], ![5 / 3, -4 / 3, 0, 0],
    ![5 / 3, 0, 4 / 3, 0], ![5 / 3, 0, -4 / 3, 0],
    ![5 / 3, 0, 0, 4 / 3], ![5 / 3, 0, 0, -4 / 3]]

/-- The seven probes are the first seven probes of `Quantitative.probes`. -/
theorem probes7_eq (r : Fin 7) :
    probes7 r = Quantitative.probes (Fin.castLE (by norm_num) r) := by
  fin_cases r <;> rfl

/-- The linear decoder of the static scalar from the seven contractions. -/
def decoder7 (q : Fin 7 → ℝ) : ℝ :=
  9 / 64 * (q 1 + q 2 + q 3 + q 4 + q 5 + q 6) - 59 / 32 * q 0

/-- The seven-direction decoder returns the static scalar of every form. -/
theorem decoder7_charges (B : Mat 3) :
    decoder7 (fun r => quadOf B (probes7 r)) = staticScalar B := by
  simp [decoder7, staticScalar, probes7, quadOf_expand]
  ring

/-- Seven contractions within `ε` of zero give a decoded scalar within
`43 / 16 * ε` of zero. -/
theorem decoder7_bound (q : Fin 7 → ℝ) (ε : ℝ) (hq : ∀ r, |q r| ≤ ε) :
    |decoder7 q| ≤ 43 / 16 * ε := by
  obtain ⟨l0, u0⟩ := abs_le.mp (hq 0)
  obtain ⟨l1, u1⟩ := abs_le.mp (hq 1)
  obtain ⟨l2, u2⟩ := abs_le.mp (hq 2)
  obtain ⟨l3, u3⟩ := abs_le.mp (hq 3)
  obtain ⟨l4, u4⟩ := abs_le.mp (hq 4)
  obtain ⟨l5, u5⟩ := abs_le.mp (hq 5)
  obtain ⟨l6, u6⟩ := abs_le.mp (hq 6)
  unfold decoder7
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- The symmetric form `diag(-1, 17/8, 17/8, 17/8)`. -/
def sharpForm7 : Mat 3 :=
  ![![-1, 0, 0, 0],
    ![0, 17 / 8, 0, 0],
    ![0, 0, 17 / 8, 0],
    ![0, 0, 0, 17 / 8]]

/-- The factor `43/16` is attained.  The symmetric form
`diag(-1, 17/8, 17/8, 17/8)` has contractions `-1, 1, 1, 1, 1, 1, 1` on the
seven probes and static scalar `43/16`. -/
theorem decoder7_bound_sharp :
    (∀ i j, sharpForm7 i j = sharpForm7 j i) ∧
      (fun r => quadOf sharpForm7 (probes7 r)) = ![-1, 1, 1, 1, 1, 1, 1] ∧
      (∀ r, |quadOf sharpForm7 (probes7 r)| = 1) ∧
      staticScalar sharpForm7 = 43 / 16 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro i j
    fin_cases i <;> fin_cases j <;> rfl
  · funext r
    fin_cases r <;>
      norm_num [sharpForm7, probes7, quadOf, bilinOf, Fin.sum_univ_succ]
  · intro r
    fin_cases r <;>
      norm_num [sharpForm7, probes7, quadOf, bilinOf, Fin.sum_univ_succ]
  · show ((-1 : ℝ) + 17 / 8 + 17 / 8 + 17 / 8) / 2 = 43 / 16
    norm_num

/-- The seven-direction sharp form is the witness of `cap_witness` for the cap
`c = 25/9`, the squared Lorentz factor of the axial boosts.  The factor
`43/16 = 1 + 3 / (25/9 - 1)` is the optimum for that cap, and the gain to `2`
comes from the larger boost of the tetrahedral probes. -/
theorem sharpForm7_eq_capForm : capForm (25 / 9) = sharpForm7 := by
  funext i j
  fin_cases i <;> fin_cases j <;> norm_num [capForm, sharpForm7]

/-! ## Entrywise comparison -/

/-- Entries within `m` of zero give a static scalar within `2 * m` of zero. -/
theorem componentwise_scalar_bound (B : Mat 3) (m : ℝ) (hB : ∀ i j, |B i j| ≤ m) :
    |staticScalar B| ≤ 2 * m := by
  obtain ⟨l0, u0⟩ := abs_le.mp (hB 0 0)
  obtain ⟨l1, u1⟩ := abs_le.mp (hB 1 1)
  obtain ⟨l2, u2⟩ := abs_le.mp (hB 2 2)
  obtain ⟨l3, u3⟩ := abs_le.mp (hB 3 3)
  unfold staticScalar
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Through the entrywise ten-probe bound `17/8 * ε` of
`Quantitative.tensor_bound` the static scalar is within `17/4 * ε` of zero. -/
theorem ten_probe_scalar_bound (B : Mat 3) (hB : ∀ i j, B i j = B j i)
    (ε : ℝ) (hε : 0 ≤ ε)
    (hq : ∀ r, |quadOf B (Quantitative.probes r)| ≤ ε) :
    |staticScalar B| ≤ 17 / 4 * ε := by
  have h := componentwise_scalar_bound B (17 / 8 * ε)
    (Quantitative.tensor_bound B hB ε hε hq)
  linarith

/-! ## Radial arithmetic -/

/-- **Radial arithmetic.**  A source profile with `|ρ s| ≤ 2 * ε` on `[0, R]`
has `|∫ s in 0..R, ρ s * s ^ 2| / r ^ 2 ≤ 2 * ε * R ^ 3 / (3 * r ^ 2)`.  In the
static spherical reading `Φ'(r) = (1 / r ^ 2) * ∫ s in 0..r, ρ s * s ^ 2` with a
source error confined to radius `R`, the left side is the size of the
acceleration error at a radius `r` with `R ≤ r`.  The inequality uses `0 ≤ R`
alone.  For a profile that is not interval integrable the Lean integral is
zero, so no integrability hypothesis appears. -/
theorem interior_acceleration_error (ρ : ℝ → ℝ) (ε R r : ℝ) (hR : 0 ≤ R)
    (hρ : ∀ s ∈ Set.Icc (0 : ℝ) R, |ρ s| ≤ 2 * ε) :
    |∫ s in (0 : ℝ)..R, ρ s * s ^ 2| / r ^ 2 ≤ 2 * ε * R ^ 3 / (3 * r ^ 2) := by
  have hbound : IntervalIntegrable (fun s : ℝ => 2 * ε * s ^ 2) MeasureTheory.volume 0 R :=
    (by fun_prop : Continuous fun s : ℝ => 2 * ε * s ^ 2).intervalIntegrable 0 R
  have hint : ‖∫ s in (0 : ℝ)..R, ρ s * s ^ 2‖ ≤ ∫ s in (0 : ℝ)..R, 2 * ε * s ^ 2 := by
    refine intervalIntegral.norm_integral_le_of_norm_le hR ?_ hbound
    refine Filter.Eventually.of_forall fun s hs => ?_
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (sq_nonneg s)]
    exact mul_le_mul_of_nonneg_right (hρ s ⟨hs.1.le, hs.2⟩) (sq_nonneg s)
  have hpow : ∫ s in (0 : ℝ)..R, s ^ 2 = R ^ 3 / 3 := by
    rw [integral_pow]
    norm_num
  have hval : ∫ s in (0 : ℝ)..R, 2 * ε * s ^ 2 = 2 * ε * R ^ 3 / 3 := by
    rw [intervalIntegral.integral_const_mul, hpow]
    ring
  rw [Real.norm_eq_abs, hval] at hint
  calc |∫ s in (0 : ℝ)..R, ρ s * s ^ 2| / r ^ 2
      ≤ (2 * ε * R ^ 3 / 3) / r ^ 2 := div_le_div_of_nonneg_right hint (sq_nonneg r)
    _ = 2 * ε * R ^ 3 / (3 * r ^ 2) := by rw [div_div]

/-! ## Five directions are necessary -/

/-- The symmetric rank-one form `y yᵀ`. -/
def rankOneForm (y : V 3) : Mat 3 := fun i j => y i * y j

/-- The contraction of the rank-one form with `v` is the square of the pairing
of `v` with `y`. -/
theorem quadOf_rankOneForm (y v : V 3) :
    quadOf (rankOneForm y) v = (∑ i, v i * y i) ^ 2 := by
  unfold quadOf bilinOf rankOneForm
  rw [sq, Finset.sum_mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

/-- The static scalar of the rank-one form is half the sum of the squared
components of `y`. -/
theorem staticScalar_rankOneForm (y : V 3) :
    staticScalar (rankOneForm y) =
      ((y 0) ^ 2 + (y 1) ^ 2 + (y 2) ^ 2 + (y 3) ^ 2) / 2 := by
  unfold staticScalar rankOneForm
  ring

/-- **Five directions are necessary.**  No weights on four or fewer unit
timelike probes decode the static scalar of every symmetric form.  By
`exact_decoder_moments` the weights sum to `-1`, so one weight is negative and
at most three are positive.  Three vectors in four dimensions have a common
Euclidean-orthogonal vector `y ≠ 0`.  On the rank-one form `y yᵀ` the weighted
contractions sum to at most zero, while the static scalar is `|y|² / 2 > 0`. -/
theorem five_is_minimal {ι : Type*} [Fintype ι] (hcard : Fintype.card ι ≤ 4) :
    ¬ ∃ (w : ι → ℝ) (u : ι → V 3),
      (∀ j, quadOf (eta 3) (u j) = -1) ∧
      ∀ B : Mat 3, (∀ i j, B i j = B j i) →
        ∑ j, w j * quadOf B (u j) = staticScalar B := by
  classical
  rintro ⟨w, u, hu, hexact⟩
  obtain ⟨-, -, hsum⟩ := exact_decoder_moments w u hu hexact
  obtain ⟨j₀, hj₀⟩ : ∃ j, w j < 0 := by
    by_contra hcon
    have h0 : 0 ≤ ∑ j, w j :=
      Finset.sum_nonneg fun j _ => not_lt.mp fun hj => hcon ⟨j, hj⟩
    linarith
  have hP : Fintype.card {j : ι // 0 < w j} < 3 + 1 := by
    have h : Fintype.card {j : ι // 0 < w j} < Fintype.card ι :=
      Fintype.card_subtype_lt (x := j₀) (not_lt.mpr hj₀.le)
    omega
  let L : V 3 →ₗ[ℝ] ({j : ι // 0 < w j} → ℝ) :=
    { toFun := fun y j => ∑ i, u j.1 i * y i
      map_add' := fun y z => by
        funext j
        simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
      map_smul' := fun a y => by
        funext j
        simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by ring }
  have hker : LinearMap.ker L ≠ ⊥ := by
    apply LinearMap.ker_ne_bot_of_finrank_lt
    have h1 : Module.finrank ℝ ({j : ι // 0 < w j} → ℝ) =
        Fintype.card {j : ι // 0 < w j} := Module.finrank_fintype_fun_eq_card ℝ
    have h2 : Module.finrank ℝ (V 3) = 3 + 1 := Module.finrank_fin_fun ℝ
    rw [h1, h2]
    exact hP
  obtain ⟨y, hyker, hy0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hker
  have hyL : ∀ j : ι, 0 < w j → ∑ i, u j i * y i = 0 := fun j hj =>
    congrFun (LinearMap.mem_ker.mp hyker) ⟨j, hj⟩
  have hle : ∑ j, w j * quadOf (rankOneForm y) (u j) ≤ 0 := by
    apply Finset.sum_nonpos
    intro j _
    rw [quadOf_rankOneForm]
    rcases lt_or_ge 0 (w j) with hj | hj
    · rw [hyL j hj]
      simp
    · exact mul_nonpos_iff.mpr (Or.inr ⟨hj, sq_nonneg _⟩)
  have hpos : 0 < staticScalar (rankOneForm y) := by
    rw [staticScalar_rankOneForm]
    have hne : y 0 ≠ 0 ∨ y 1 ≠ 0 ∨ y 2 ≠ 0 ∨ y 3 ≠ 0 := by
      by_contra hcon
      simp only [ne_eq, not_or, not_not] at hcon
      apply hy0
      funext i
      fin_cases i
      · exact hcon.1
      · exact hcon.2.1
      · exact hcon.2.2.1
      · exact hcon.2.2.2
    have h0 := sq_nonneg (y 0)
    have h1 := sq_nonneg (y 1)
    have h2 := sq_nonneg (y 2)
    have h3 := sq_nonneg (y 3)
    rcases hne with h | h | h | h
    · have hp := lt_of_le_of_ne (sq_nonneg (y 0)) (Ne.symm (pow_ne_zero 2 h))
      linarith
    · have hp := lt_of_le_of_ne (sq_nonneg (y 1)) (Ne.symm (pow_ne_zero 2 h))
      linarith
    · have hp := lt_of_le_of_ne (sq_nonneg (y 2)) (Ne.symm (pow_ne_zero 2 h))
      linarith
    · have hp := lt_of_le_of_ne (sq_nonneg (y 3)) (Ne.symm (pow_ne_zero 2 h))
      linarith
  rw [hexact (rankOneForm y) (fun i j => mul_comm _ _)] at hle
  linarith

/-! ## Sorry and axiom audit -/

assert_no_sorry probes_unit_future
assert_no_sorry quadOf_expand
assert_no_sorry decoder_charges
assert_no_sorry decoder_bound_weighted
assert_no_sorry decoder_bound
assert_no_sorry sharpForm_symm
assert_no_sorry decoder_bound_sharp
assert_no_sorry static_scalar_bound
assert_no_sorry residual_charge_unit
assert_no_sorry staticScalar_residual
assert_no_sorry small_ball_scalar_bound
assert_no_sorry timeForm_symm
assert_no_sorry spaceForm_symm
assert_no_sorry quadOf_timeForm
assert_no_sorry quadOf_spaceForm
assert_no_sorry quadOf_eta
assert_no_sorry unit_time_sq
assert_no_sorry one_le_time_sq
assert_no_sorry exact_decoder_moments
assert_no_sorry boost_capped_lower_bound
assert_no_sorry exact_decoder_weight_bound
assert_no_sorry boost_two_lower_bound
assert_no_sorry decoder_eq_weighted_sum
assert_no_sorry tetrahedral_attains
assert_no_sorry general_cap_attained
assert_no_sorry capForm_symm
assert_no_sorry quadOf_capForm
assert_no_sorry cap_contraction_interval
assert_no_sorry cap_witness
assert_no_sorry cap_witness_two
assert_no_sorry probes7_eq
assert_no_sorry decoder7_charges
assert_no_sorry decoder7_bound
assert_no_sorry decoder7_bound_sharp
assert_no_sorry sharpForm7_eq_capForm
assert_no_sorry componentwise_scalar_bound
assert_no_sorry ten_probe_scalar_bound
assert_no_sorry interior_acceleration_error
assert_no_sorry quadOf_rankOneForm
assert_no_sorry staticScalar_rankOneForm
assert_no_sorry five_is_minimal

#print axioms probes_unit_future
#print axioms quadOf_expand
#print axioms decoder_charges
#print axioms decoder_bound_weighted
#print axioms decoder_bound
#print axioms sharpForm_symm
#print axioms decoder_bound_sharp
#print axioms static_scalar_bound
#print axioms residual_charge_unit
#print axioms staticScalar_residual
#print axioms small_ball_scalar_bound
#print axioms timeForm_symm
#print axioms spaceForm_symm
#print axioms quadOf_timeForm
#print axioms quadOf_spaceForm
#print axioms quadOf_eta
#print axioms unit_time_sq
#print axioms one_le_time_sq
#print axioms exact_decoder_moments
#print axioms boost_capped_lower_bound
#print axioms exact_decoder_weight_bound
#print axioms boost_two_lower_bound
#print axioms decoder_eq_weighted_sum
#print axioms tetrahedral_attains
#print axioms general_cap_attained
#print axioms capForm_symm
#print axioms quadOf_capForm
#print axioms cap_contraction_interval
#print axioms cap_witness
#print axioms cap_witness_two
#print axioms probes7_eq
#print axioms decoder7_charges
#print axioms decoder7_bound
#print axioms decoder7_bound_sharp
#print axioms sharpForm7_eq_capForm
#print axioms componentwise_scalar_bound
#print axioms ten_probe_scalar_bound
#print axioms interior_acceleration_error
#print axioms quadOf_rankOneForm
#print axioms staticScalar_rankOneForm
#print axioms five_is_minimal

end

end OPH.EinsteinBranch.StaticScalar
