import ObserverPatchHolography.EinsteinBranch.StaticScalarReadout
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Extra gravity from the entropy of shared records

WHAT IS PROVED.  A regional reader records an entropy contrast `s` on a proper
ball of radius `ℓ`.  A luminous inventory accounts for the part `sLum` of it:
`|sLum - 2π C_ℓ T| ≤ eb` with `T` the contraction of the luminous stress and
`C_ℓ = 4π ℓ⁴ / 15`.  The area contrast `a` of the same ball obeys
`|a + C_ℓ (G - Λ)| ≤ ea`, and the whole record is stationary,
`|s + η a| ≤ es`.  Then

* `|G - Λ - (2π/η) T - (s - sLum) / (η C_ℓ)| ≤ (eb + η ea + es) / (η C_ℓ)`
  (`luminous_residual_bound`).  The Einstein residual that the luminous
  inventory leaves is the entropy contrast of the records it omits, divided
  by `η C_ℓ`.  A contrast above the three allowances forces a positive
  residual (`luminous_residual_pos`), with the lower bound
  `luminous_residual_lower`.
* Read in the ten directions of `Quantitative.probes`, the omitted contrasts
  `s r - sLum r` are the contractions of one symmetric form
  `sharedStress ℓ s sLum` (`sharedStress_symm`, `sharedStress_charge`), and
  `G + Λ η - (2π/η) (T + sharedStress)` is within `17/8` of the per-direction
  bound in every entry (`shared_record_tensor_bound`).  An entry of the shared
  stress above twice that bound excludes the luminous inventory as the whole
  source (`luminous_only_excluded`).
* Read in the five directions of `StaticScalar.probes`, the static scalar of
  the luminous residual is within twice the per-direction bound of
  `StaticScalar.decoder` applied to `(s r - sLum r) / (η C_ℓ)`
  (`shared_record_scalar_bound`).  For a contrast `j₀ γ² + k (γ² - 1)` in a
  frame of Lorentz factor `γ` the decoded value is `(j₀ + 3 k) / (2 η C_ℓ)`
  (`decoder_isotropic`), and for a cold contrast `j₀ γ²` it is
  `j₀ / (2 η C_ℓ)` (`decoder_cold`, `shared_record_cold_bound`,
  `shared_record_cold_pos`).
* A uniform cold contrast `j₀` on balls of radius `ℓ` inside radius `R` gives
  the radial integral `5 j₀ R³ / (8 π η ℓ⁴ r²)` at radius `r`
  (`uniform_cold_acceleration`).

USE.  With `G_N = 1 / (4 η)` the factor `2π/η` is `8π G_N`.  The form
`sharedStress` therefore enters the Einstein relation at the coupling of the
luminous stress, and `stressOf ℓ j = 15 j / (8 π² ℓ⁴)` (`stressOf_eq`) is the
stress contraction that an omitted entropy contrast `j` is worth.  The
conclusion uses the stationarity of the whole record.  It needs no separate
weighing of the omitted records as a stress and no hypothesis that the
geometry couples to every source alike.  In a static weak-field reading the
static scalar is the source of the potential that observers at rest infer from
their clock rates and from released probes, so `uniform_cold_acceleration` is
the extra inward acceleration at an exterior radius.

DECLARED INPUTS.  The entropy contrasts `s r` and `sLum r`, the area contrasts
`a r`, their allowances, the gain `η`, the radius `ℓ` and the forms `G` and `T`
enter as real data.  The module proves algebra and one integral.  It does not
establish that a physical record satisfies the three bounds, and it constructs
no regional entropy, area reading or metric.

Axiom audit.  The module adds no axiom and uses no native decision procedure.
The audit lines at the end of the file show at most `propext`,
`Classical.choice` and `Quot.sound`.
-/

namespace OPH.EinsteinBranch.SharedRecord

noncomputable section

/-! ## One direction -/

/-- The stress contraction that an entropy contrast `j` is worth on a proper
ball of radius `ℓ`: `j / (2π C_ℓ)`. -/
def stressOf (ℓ j : ℝ) : ℝ := j / (2 * Real.pi * Quantitative.coefficient ℓ)

/-- The stress worth of an entropy contrast in closed form,
`15 j / (8 π² ℓ⁴)`. -/
theorem stressOf_eq (ℓ j : ℝ) (hℓ : 0 < ℓ) :
    stressOf ℓ j = 15 / (8 * Real.pi ^ 2 * ℓ ^ 4) * j := by
  have hπ : Real.pi ≠ 0 := Real.pi_ne_zero
  have hℓ' : ℓ ≠ 0 := hℓ.ne'
  unfold stressOf Quantitative.coefficient
  field_simp
  ring

/-- The stress worth is positive exactly for a positive contrast. -/
theorem stressOf_pos_iff (ℓ j : ℝ) (hℓ : 0 < ℓ) : 0 < stressOf ℓ j ↔ 0 < j := by
  have hc : 0 < 2 * Real.pi * Quantitative.coefficient ℓ :=
    mul_pos (mul_pos two_pos Real.pi_pos) (Quantitative.coefficient_pos ℓ hℓ)
  unfold stressOf
  exact div_pos_iff_of_pos_right hc

/-- Adding the stress worth of `s - sLum` to the luminous contraction turns
the luminous first-law residual into the residual of the whole entropy. -/
theorem whole_entropy_residual (s sLum T ℓ : ℝ) (hℓ : 0 < ℓ) :
    s - 2 * Real.pi * Quantitative.coefficient ℓ * (T + stressOf ℓ (s - sLum)) =
      sLum - 2 * Real.pi * Quantitative.coefficient ℓ * T := by
  have hπ : Real.pi ≠ 0 := Real.pi_ne_zero
  have hc : Quantitative.coefficient ℓ ≠ 0 := (Quantitative.coefficient_pos ℓ hℓ).ne'
  unfold stressOf
  field_simp
  ring

/-- The coupled stress worth of `s - sLum` is `(s - sLum) / (η C_ℓ)`. -/
theorem coupled_stressOf (s sLum η ℓ : ℝ) (hη : 0 < η) (hℓ : 0 < ℓ) :
    (2 * Real.pi / η) * stressOf ℓ (s - sLum) =
      (s - sLum) / (η * Quantitative.coefficient ℓ) := by
  have hπ : Real.pi ≠ 0 := Real.pi_ne_zero
  have hη' : η ≠ 0 := hη.ne'
  have hc : Quantitative.coefficient ℓ ≠ 0 := (Quantitative.coefficient_pos ℓ hℓ).ne'
  unfold stressOf
  field_simp

/-- **The luminous residual is the omitted entropy contrast.**  The luminous
inventory accounts for `sLum` within `eb`, the area contrast reads the
geometry within `ea`, and the whole entropy contrast `s` is stationary against
the area within `es`.  Then the residual of the luminous Einstein relation is
within `(eb + η ea + es) / (η C_ℓ)` of `(s - sLum) / (η C_ℓ)`. -/
theorem luminous_residual_bound (s sLum a G T Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : |sLum - 2 * Real.pi * Quantitative.coefficient ℓ * T| ≤ eb)
    (ha : |a + Quantitative.coefficient ℓ * (G - Λ)| ≤ ea)
    (hs : |s + η * a| ≤ es) :
    |G - Λ - (2 * Real.pi / η) * T - (s - sLum) / (η * Quantitative.coefficient ℓ)| ≤
      (eb + η * ea + es) / (η * Quantitative.coefficient ℓ) := by
  have h := Quantitative.residual_bound s a G (T + stressOf ℓ (s - sLum)) Λ η ℓ eb ea es
    hη hℓ (by rw [whole_entropy_residual s sLum T ℓ hℓ]; exact hb) ha hs
  have hE : G - Λ - (2 * Real.pi / η) * (T + stressOf ℓ (s - sLum)) =
      G - Λ - (2 * Real.pi / η) * T - (s - sLum) / (η * Quantitative.coefficient ℓ) := by
    rw [mul_add, coupled_stressOf s sLum η ℓ hη hℓ]
    ring
  rw [hE] at h
  exact h

/-- The luminous residual is at least the omitted contrast less the three
allowances, divided by `η C_ℓ`. -/
theorem luminous_residual_lower (s sLum a G T Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : |sLum - 2 * Real.pi * Quantitative.coefficient ℓ * T| ≤ eb)
    (ha : |a + Quantitative.coefficient ℓ * (G - Λ)| ≤ ea)
    (hs : |s + η * a| ≤ es) :
    (s - sLum - (eb + η * ea + es)) / (η * Quantitative.coefficient ℓ) ≤
      G - Λ - (2 * Real.pi / η) * T := by
  have h := (abs_le.mp
    (luminous_residual_bound s sLum a G T Λ η ℓ eb ea es hη hℓ hb ha hs)).1
  rw [sub_div]
  linarith

/-- **A contrast above the allowances forces extra curvature.**  If the
omitted entropy contrast exceeds `eb + η ea + es`, the geometry contraction
exceeds what the luminous inventory sources. -/
theorem luminous_residual_pos (s sLum a G T Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : |sLum - 2 * Real.pi * Quantitative.coefficient ℓ * T| ≤ eb)
    (ha : |a + Quantitative.coefficient ℓ * (G - Λ)| ≤ ea)
    (hs : |s + η * a| ≤ es)
    (hj : eb + η * ea + es < s - sLum) :
    0 < G - Λ - (2 * Real.pi / η) * T := by
  have hc : 0 < η * Quantitative.coefficient ℓ :=
    mul_pos hη (Quantitative.coefficient_pos ℓ hℓ)
  have hlow := luminous_residual_lower s sLum a G T Λ η ℓ eb ea es hη hℓ hb ha hs
  have hpos : 0 < (s - sLum - (eb + η * ea + es)) / (η * Quantitative.coefficient ℓ) :=
    div_pos (by linarith) hc
  linarith

/-! ## Ten directions: the shared stress -/

/-- The matrix of ten coordinates is symmetric. -/
theorem matrix_symm (x : Quantitative.Coords) :
    ∀ i j, Quantitative.matrix x i j = Quantitative.matrix x j i := by
  intro i j
  fin_cases i <;> fin_cases j <;> rfl

/-- The symmetric form whose contraction with probe `r` of
`Quantitative.probes` is the stress worth of the omitted contrast
`s r - sLum r`. -/
def sharedStress (ℓ : ℝ) (s sLum : Fin 10 → ℝ) : Mat 3 :=
  Quantitative.matrix (Quantitative.decoder fun r => stressOf ℓ (s r - sLum r))

/-- The shared stress is symmetric. -/
theorem sharedStress_symm (ℓ : ℝ) (s sLum : Fin 10 → ℝ) :
    ∀ i j, sharedStress ℓ s sLum i j = sharedStress ℓ s sLum j i :=
  matrix_symm _

/-- The contraction of the shared stress with probe `r` is the stress worth of
the omitted contrast in that direction. -/
theorem sharedStress_charge (ℓ : ℝ) (s sLum : Fin 10 → ℝ) (r : Fin 10) :
    quadOf (sharedStress ℓ s sLum) (Quantitative.probes r) =
      stressOf ℓ (s r - sLum r) := by
  unfold sharedStress
  rw [← Quantitative.design_eq_charge, Quantitative.design_decoder]

/-- The contraction of a sum of two forms is the sum of the contractions. -/
theorem quadOf_add (A B : Mat 3) (u : V 3) :
    quadOf (fun i j => A i j + B i j) u = quadOf A u + quadOf B u := by
  have h : (fun i j => A i j + B i j) = fun i j => A i j - (-1) * B i j := by
    funext i j
    ring
  rw [h, quadOf_sub_smul]
  ring

/-- **The shared records enter the Einstein relation as a stress.**  Ten
readers record the whole entropy contrast `s r`, the luminous part `sLum r`
and the area contrast `a r` of their proper balls.  Then
`G + Λ η - (2π/η) (T + sharedStress ℓ s sLum)` is within `17/8` of the
per-direction bound in every entry.  The source added to the luminous stress
is built from the entropy records alone. -/
theorem shared_record_tensor_bound (G T : Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (s sLum a : Fin 10 → ℝ) (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea) (hes : 0 ≤ es)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (Quantitative.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (Quantitative.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es) (i j : Fin 4) :
    |Quantitative.residual G (fun k l => T k l + sharedStress ℓ s sLum k l) Λ η i j| ≤
      17 / 8 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) := by
  refine Quantitative.small_ball_tensor_bound G _ hG ?_ s a Λ η ℓ eb ea es
    hη hℓ heb hea hes ?_ ha hs i j
  · intro k l
    show T k l + sharedStress ℓ s sLum k l = T l k + sharedStress ℓ s sLum l k
    rw [hT k l, sharedStress_symm ℓ s sLum k l]
  · intro r
    rw [quadOf_add, sharedStress_charge, whole_entropy_residual _ _ _ ℓ hℓ]
    exact hb r

/-- The luminous residual less the residual with a further source `J` is
`(2π/η) J`. -/
theorem residual_sub_shared (G T J : Mat 3) (Λ η : ℝ) (i j : Fin 4) :
    Quantitative.residual G T Λ η i j -
        Quantitative.residual G (fun k l => T k l + J k l) Λ η i j =
      (2 * Real.pi / η) * J i j := by
  simp only [Quantitative.residual]
  ring

/-- **A resolved shared stress excludes the luminous inventory as the whole
source.**  If an entry of the coupled shared stress exceeds twice the tensor
bound, the luminous Einstein residual exceeds the tensor bound in that entry. -/
theorem luminous_only_excluded (G T : Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (s sLum a : Fin 10 → ℝ) (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea) (hes : 0 ≤ es)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (Quantitative.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (Quantitative.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es) (i j : Fin 4)
    (hbig : 17 / 4 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) <
      |(2 * Real.pi / η) * sharedStress ℓ s sLum i j|) :
    17 / 8 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) <
      |Quantitative.residual G T Λ η i j| := by
  have hwith := shared_record_tensor_bound G T hG hT s sLum a Λ η ℓ eb ea es
    hη hℓ heb hea hes hb ha hs i j
  have hsub := residual_sub_shared G T (sharedStress ℓ s sLum) Λ η i j
  have htri : |(2 * Real.pi / η) * sharedStress ℓ s sLum i j| ≤
      |Quantitative.residual G T Λ η i j| +
        |Quantitative.residual G (fun k l => T k l + sharedStress ℓ s sLum k l) Λ η i j| := by
    rw [← hsub]
    exact abs_sub _ _
  linarith

/-! ## Five directions: the static scalar -/

/-- The five-direction decoder is linear in its contractions. -/
theorem decoder_sub (q q' : Fin 5 → ℝ) :
    StaticScalar.decoder q - StaticScalar.decoder q' =
      StaticScalar.decoder fun r => q r - q' r := by
  unfold StaticScalar.decoder
  ring

/-- **The static source that the luminous inventory misses.**  Five readers,
one at rest and four at Lorentz factor `2`, record the whole entropy contrast,
the luminous part and the area contrast of their proper balls.  The static
scalar of the luminous residual is within twice the per-direction bound of the
decoder applied to the omitted contrasts over `η C_ℓ`. -/
theorem shared_record_scalar_bound (G T : Mat 3)
    (s sLum a : Fin 5 → ℝ) (Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (StaticScalar.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (StaticScalar.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es) :
    |StaticScalar.staticScalar (Quantitative.residual G T Λ η) -
        StaticScalar.decoder
          (fun r => (s r - sLum r) / (η * Quantitative.coefficient ℓ))| ≤
      2 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) := by
  rw [← StaticScalar.decoder_charges, decoder_sub]
  apply StaticScalar.decoder_bound
  intro r
  show |quadOf (Quantitative.residual G T Λ η) (StaticScalar.probes r) -
      (s r - sLum r) / (η * Quantitative.coefficient ℓ)| ≤ _
  rw [StaticScalar.residual_charge_unit G T Λ η (StaticScalar.probes r)
    (StaticScalar.probes_unit_future r).1]
  exact luminous_residual_bound (s r) (sLum r) (a r)
    (quadOf G (StaticScalar.probes r)) (quadOf T (StaticScalar.probes r))
    Λ η ℓ eb ea es hη hℓ (hb r) (ha r) (hs r)

/-- A contrast `j₀ γ² + k (γ² - 1)` in a frame of Lorentz factor `γ`, read on
the five probes and divided by `c`, decodes to `(j₀ + 3 k) / (2 c)`.  Here `j₀`
is the contrast of the reader at rest and `k` the contrast that a pressure
adds in a moving frame. -/
theorem decoder_isotropic (j₀ k c : ℝ) :
    StaticScalar.decoder (fun r =>
        (j₀ * (StaticScalar.probes r 0) ^ 2 +
          k * ((StaticScalar.probes r 0) ^ 2 - 1)) / c) =
      (j₀ + 3 * k) / (2 * c) := by
  simp [StaticScalar.decoder, StaticScalar.probes]
  ring

/-- A cold contrast `j₀ γ²`, read on the five probes and divided by `c`,
decodes to `j₀ / (2 c)`. -/
theorem decoder_cold (j₀ c : ℝ) :
    StaticScalar.decoder (fun r => j₀ * (StaticScalar.probes r 0) ^ 2 / c) =
      j₀ / (2 * c) := by
  simp [StaticScalar.decoder, StaticScalar.probes]
  ring

/-- **Cold shared records.**  If the omitted contrast of each of the five
readers is `j₀` times the square of its Lorentz factor, the static scalar of
the luminous residual is within twice the per-direction bound of
`j₀ / (2 η C_ℓ)`. -/
theorem shared_record_cold_bound (G T : Mat 3)
    (s sLum a : Fin 5 → ℝ) (j₀ Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (StaticScalar.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (StaticScalar.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es)
    (hcold : ∀ r, s r - sLum r = j₀ * (StaticScalar.probes r 0) ^ 2) :
    |StaticScalar.staticScalar (Quantitative.residual G T Λ η) -
        j₀ / (2 * (η * Quantitative.coefficient ℓ))| ≤
      2 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) := by
  have h := shared_record_scalar_bound G T s sLum a Λ η ℓ eb ea es hη hℓ hb ha hs
  have hfun : (fun r => (s r - sLum r) / (η * Quantitative.coefficient ℓ)) =
      fun r => j₀ * (StaticScalar.probes r 0) ^ 2 / (η * Quantitative.coefficient ℓ) := by
    funext r
    rw [hcold r]
  rw [hfun, decoder_cold] at h
  exact h

/-- **Extra attraction from cold shared records.**  A cold omitted contrast
`j₀` above four times the three allowances gives the luminous residual a
positive static scalar: observers at rest infer a larger source of their
potential than the luminous inventory supplies. -/
theorem shared_record_cold_pos (G T : Mat 3)
    (s sLum a : Fin 5 → ℝ) (j₀ Λ η ℓ eb ea es : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (hb : ∀ r, |sLum r - 2 * Real.pi * Quantitative.coefficient ℓ *
      quadOf T (StaticScalar.probes r)| ≤ eb)
    (ha : ∀ r, |a r + Quantitative.coefficient ℓ *
      (quadOf G (StaticScalar.probes r) - Λ)| ≤ ea)
    (hs : ∀ r, |s r + η * a r| ≤ es)
    (hcold : ∀ r, s r - sLum r = j₀ * (StaticScalar.probes r 0) ^ 2)
    (hj : 4 * (eb + η * ea + es) < j₀) :
    0 < StaticScalar.staticScalar (Quantitative.residual G T Λ η) := by
  have hc : 0 < η * Quantitative.coefficient ℓ :=
    mul_pos hη (Quantitative.coefficient_pos ℓ hℓ)
  have h := (abs_le.mp
    (shared_record_cold_bound G T s sLum a j₀ Λ η ℓ eb ea es hη hℓ hb ha hs hcold)).1
  have hsplit : j₀ / (2 * (η * Quantitative.coefficient ℓ)) -
      2 * ((eb + η * ea + es) / (η * Quantitative.coefficient ℓ)) =
      (j₀ - 4 * (eb + η * ea + es)) / (2 * (η * Quantitative.coefficient ℓ)) := by
    field_simp
    ring
  have hpos : 0 < (j₀ - 4 * (eb + η * ea + es)) /
      (2 * (η * Quantitative.coefficient ℓ)) :=
    div_pos (by linarith) (mul_pos two_pos hc)
  linarith

/-! ## The reading at an exterior radius -/

/-- **Uniform cold shared records.**  A static source `j₀ / (2 η C_ℓ)` that is
uniform inside radius `R` has radial integral `5 j₀ R³ / (8 π η ℓ⁴ r²)` at
radius `r`.  In the static spherical reading
`Φ'(r) = (1 / r ^ 2) * ∫ s in 0..r, ρ s * s ^ 2` this is the extra inward
acceleration at an exterior radius `r`. -/
theorem uniform_cold_acceleration (j₀ η ℓ R r : ℝ) (hη : 0 < η) (hℓ : 0 < ℓ)
    (hr : r ≠ 0) :
    (1 / r ^ 2) * ∫ x in (0 : ℝ)..R,
        j₀ / (2 * (η * Quantitative.coefficient ℓ)) * x ^ 2 =
      5 * j₀ * R ^ 3 / (8 * Real.pi * η * ℓ ^ 4 * r ^ 2) := by
  have hπ : Real.pi ≠ 0 := Real.pi_ne_zero
  have hη' : η ≠ 0 := hη.ne'
  have hℓ' : ℓ ≠ 0 := hℓ.ne'
  have hpow : ∫ x in (0 : ℝ)..R, x ^ 2 = R ^ 3 / 3 := by
    rw [integral_pow]
    norm_num
  rw [intervalIntegral.integral_const_mul, hpow]
  unfold Quantitative.coefficient
  field_simp
  ring

assert_no_sorry stressOf_eq
assert_no_sorry stressOf_pos_iff
assert_no_sorry whole_entropy_residual
assert_no_sorry coupled_stressOf
assert_no_sorry luminous_residual_bound
assert_no_sorry luminous_residual_lower
assert_no_sorry luminous_residual_pos
assert_no_sorry matrix_symm
assert_no_sorry sharedStress_symm
assert_no_sorry sharedStress_charge
assert_no_sorry quadOf_add
assert_no_sorry shared_record_tensor_bound
assert_no_sorry residual_sub_shared
assert_no_sorry luminous_only_excluded
assert_no_sorry decoder_sub
assert_no_sorry shared_record_scalar_bound
assert_no_sorry decoder_isotropic
assert_no_sorry decoder_cold
assert_no_sorry shared_record_cold_bound
assert_no_sorry shared_record_cold_pos
assert_no_sorry uniform_cold_acceleration

#print axioms stressOf_eq
#print axioms stressOf_pos_iff
#print axioms whole_entropy_residual
#print axioms coupled_stressOf
#print axioms luminous_residual_bound
#print axioms luminous_residual_lower
#print axioms luminous_residual_pos
#print axioms matrix_symm
#print axioms sharedStress_symm
#print axioms sharedStress_charge
#print axioms quadOf_add
#print axioms shared_record_tensor_bound
#print axioms residual_sub_shared
#print axioms luminous_only_excluded
#print axioms decoder_sub
#print axioms shared_record_scalar_bound
#print axioms decoder_isotropic
#print axioms decoder_cold
#print axioms shared_record_cold_bound
#print axioms shared_record_cold_pos
#print axioms uniform_cold_acceleration

end

end OPH.EinsteinBranch.SharedRecord
