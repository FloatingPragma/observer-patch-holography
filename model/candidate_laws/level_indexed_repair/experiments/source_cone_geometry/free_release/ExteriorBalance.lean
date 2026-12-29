import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local algebra of the static round exterior in "Two balances for a static
round exterior". Here `r` is areal radius, `f` is the inverse radial metric
coefficient, `df = f′`, and `q = w′/w` for positive squared lapse `w`.
The boost formula uses a vanishing rest-frame mixed time-radial component. -/

namespace OPH.FreeRelease

noncomputable def massLength (r f : ℝ) := r * (1 - f) / 2
def rest (r f df : ℝ) := 1 - f - r * df
def radial (r f q : ℝ) := f - 1 + r * f * q
def boost (t R P : ℝ) := (1 + t) * R + t * P
noncomputable def inward (f q : ℝ) := f * q / 2

/-- The exact residual in areal-radius acceleration for a radial geodesic
at rest on the shell. The probe's proper time measures the derivatives. -/
theorem release_decomposition (r f q t R μ : ℝ) (hr : 0 < r) (ht : 0 < t) :
    inward f q - μ / r^2 = (massLength r f - μ) / r^2 +
      (boost t R (radial r f q) - (1+t)*R) / (2*t*r) := by
  unfold inward massLength boost radial
  field_simp [ne_of_gt hr, ne_of_gt ht]
  ring

/-- Exact vacuum balances and the independent mass equality give the
inverse-square reading at the registered areal radius. -/
theorem exact_release (r f df q t μ : ℝ) (hr : 0 < r) (ht : 0 < t)
    (hm : massLength r f = μ) (h₀ : rest r f df = 0)
    (hb : boost t (rest r f df) (radial r f q) = 0) :
    inward f q = μ/r^2 := by
  have h := release_decomposition r f q t (rest r f df) μ hr ht
  rw [hm, hb, h₀] at h
  simpa [sub_eq_zero] using h

/-- Pointwise error given an independently established mass-length interval
and bounded rest and boosted vacuum balances on the same shell. -/
theorem release_error (r f df q t μ em e₀ e₁ : ℝ) (hr : 0 < r) (ht : 0 < t)
    (hm : |massLength r f - μ| ≤ em) (h₀ : |rest r f df| ≤ e₀)
    (h₁ : |boost t (rest r f df) (radial r f q)| ≤ e₁) :
    |inward f q - μ/r^2| ≤ em/r^2 + (e₁ + (1+t)*e₀)/(2*t*r) := by
  have ht' : 0 ≤ 1+t := by linarith
  have hd : 0 < 2*t*r := by positivity
  have hr' : 0 < r^2 := by positivity
  let R := rest r f df
  have hp : |boost t R (radial r f q) - (1+t)*R| ≤ e₁ + (1+t)*e₀ := by
    calc
      _ ≤ |boost t R (radial r f q)| + |(1+t)*R| := abs_sub _ _
      _ ≤ _ := by
        rw [abs_mul, abs_of_nonneg ht']
        exact add_le_add h₁ (mul_le_mul_of_nonneg_left h₀ ht')
  rw [release_decomposition r f q t R μ hr ht]
  refine (abs_add_le _ _).trans ?_
  rw [abs_div, abs_div, abs_of_pos hd, abs_of_pos hr']
  exact add_le_add (div_le_div_of_nonneg_right hm hr'.le)
    (div_le_div_of_nonneg_right hp hd.le)

/-- A strict mass margin certifies the sign at finite resolution. -/
theorem inward_of_margin (r f df q t μ em e₀ e₁ : ℝ) (hr : 0 < r) (ht : 0 < t)
    (hm : |massLength r f - μ| ≤ em) (h₀ : |rest r f df| ≤ e₀)
    (h₁ : |boost t (rest r f df) (radial r f q)| ≤ e₁)
    (margin : em + r * (e₁ + (1+t)*e₀)/(2*t) < μ) : 0 < inward f q := by
  have h := (abs_le.mp (release_error r f df q t μ em e₀ e₁ hr ht hm h₀ h₁)).1
  have m : em/r^2 + (e₁ + (1+t)*e₀)/(2*t*r) < μ/r^2 := by
    apply (lt_div_iff₀ (by positivity : 0 < r^2)).2
    convert margin using 1
    field_simp [ne_of_gt hr, ne_of_gt ht]
  linarith

/-- A constant lapse on the same exterior spatial metric agrees with its
mass and rest balance, predicts zero fall, and fails the nonzero boost. -/
theorem constant_lapse_control (r μ t : ℝ) (hr : 0 < r) :
    let f := 1 - 2*μ/r
    let R := rest r f (2*μ/r^2)
    massLength r f = μ ∧ R = 0 ∧ inward f 0 = 0 ∧
      boost t R (radial r f 0) = -(2*t*μ/r) := by
  dsimp [massLength, rest, inward, boost, radial]
  refine ⟨?_, ?_, ?_, ?_⟩
  all_goals
    field_simp [ne_of_gt hr]
    ring

/-- The average of the two radial null contractions in rest-frame units,
multiplied by r². The opposite directions cancel the mixed component. -/
def nullPair (r f df q : ℝ) := rest r f df + radial r f q

theorem null_pair_identity (r f df q : ℝ) :
    nullPair r f df q = r * (f*q - df) := by
  unfold nullPair rest radial
  ring

/-- A one-sided null reading and a spatial survey suffice for a strictly
inward release. No numerical timelike boost or assumed Newton coupling. -/
theorem inward_of_null_floor (r f df q d e : ℝ) (hr : 0 < r)
    (survey : d ≤ df) (reading : -e ≤ nullPair r f df q)
    (sensitivity : e < r*d) : 0 < inward f q := by
  rw [null_pair_identity] at reading
  have hs := mul_le_mul_of_nonneg_left survey hr.le
  have h : 0 < r * (f*q) := by nlinarith
  have hp : 0 < f*q := pos_of_mul_pos_right h hr.le
  unfold inward
  linarith

/-- Both compared shells can share an unknown spatially constant clock rate
only if the null-pair response offsets the entire spatial log-ratio. This
is the endpoint error test after integrating the static annulus identity. -/
theorem outer_rate_exceeds_inner (logClockRatio logShape integral lower e : ℝ)
    (transfer : 2*logClockRatio = logShape + integral)
    (survey : lower ≤ logShape) (reading : -e ≤ integral) (sensitivity : e < lower) :
    0 < logClockRatio := by linarith

assert_no_sorry null_pair_identity
assert_no_sorry inward_of_null_floor
assert_no_sorry outer_rate_exceeds_inner

/-- Choose a moving-observer sensitivity from independently bounded errors.
Both sides of this equivalence use the same error budget at the selected boost. -/
theorem required_boost (r t μ em e₀ e₁ : ℝ) (hr : 0 < r) (ht : 0 < t) :
    em + r*(e₁+(1+t)*e₀)/(2*t) < μ ↔
    e₀+e₁ < t*(2*(μ-em)/r - e₀) := by
  rw [← lt_sub_iff_add_lt', div_lt_iff₀ (by positivity : 0 < 2*t)]
  constructor
  · intro h
    apply (mul_lt_mul_iff_left₀ hr).mp
    field_simp
    nlinarith
  · intro h
    have h' := mul_lt_mul_of_pos_left h hr
    field_simp at h'
    nlinarith

/-- Matched areal radius and boost on source and reference preparations.
Only the differences of the three independently bounded readings enter. -/
theorem paired_release_error (r t f₀ f₁ q₀ q₁ R₀ R₁ μ em e₀ e₁ : ℝ)
    (hr : 0 < r) (ht : 0 < t)
    (hm : |(massLength r f₁ - massLength r f₀) - μ| ≤ em)
    (hrest : |R₁ - R₀| ≤ e₀)
    (hboost : |boost t R₁ (radial r f₁ q₁) -
        boost t R₀ (radial r f₀ q₀)| ≤ e₁) :
    |(inward f₁ q₁ - inward f₀ q₀) - μ/r^2| ≤
      em/r^2 + (e₁ + (1+t)*e₀)/(2*t*r) := by
  let ΔB := boost t R₁ (radial r f₁ q₁) - boost t R₀ (radial r f₀ q₀)
  have decomp : (inward f₁ q₁ - inward f₀ q₀) - μ/r^2 =
      ((massLength r f₁ - massLength r f₀) - μ)/r^2 +
      (ΔB - (1+t)*(R₁-R₀))/(2*t*r) := by
    dsimp [ΔB, inward, boost, radial, massLength]
    field_simp [ne_of_gt hr, ne_of_gt ht]
    ring
  have hcoeff : 0 < 1+t := by linarith
  have hnum : |ΔB - (1+t)*(R₁-R₀)| ≤ e₁ + (1+t)*e₀ := by
    refine (abs_sub _ _).trans (add_le_add hboost ?_)
    rw [abs_mul, abs_of_pos hcoeff]
    exact mul_le_mul_of_nonneg_left hrest hcoeff.le
  rw [decomp]
  refine (abs_add_le _ _).trans ?_
  rw [abs_div, abs_div, abs_of_pos (by positivity : 0 < r^2),
      abs_of_pos (by positivity : 0 < 2*t*r)]
  exact add_le_add (div_le_div_of_nonneg_right hm (by positivity))
    (div_le_div_of_nonneg_right hnum (by positivity))

theorem common_vacuum_cancels (r m₀ m₁ Λ : ℝ) :
    (m₁/r^2 - Λ*r/3) - (m₀/r^2 - Λ*r/3) = (m₁-m₀)/r^2 := by ring

assert_no_sorry paired_release_error
assert_no_sorry common_vacuum_cancels

assert_no_sorry required_boost
assert_no_sorry release_decomposition
assert_no_sorry exact_release
assert_no_sorry release_error
assert_no_sorry inward_of_margin
assert_no_sorry constant_lapse_control

end OPH.FreeRelease
