import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.SurveyedFlightDifference

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- Relative to the launch, any linear combination of visited offsets is
    invisible to a linear reader that vanishes at all of those offsets. -/
theorem leg_difference (read : V →ₗ[ℝ] ℝ) (p q : V) (u v : ℝ)
    (hp : read p = 0) (hq : read q = 0) :
    read (u • p + v • q) = 0 := by
  simp [hp, hq]

/-- A source-directed contribution then requires a measured background
    difference with the opposite component, for any strength or dating. -/
theorem required_background (read : V →ₗ[ℝ] ℝ)
    (occupied vacant background source site : V) (strength : ℝ)
    (ho : read occupied = 0) (hv : read vacant = 0)
    (hs : read source = 1) (hx : read site = 0)
    (balance : occupied - vacant = background + strength • (source - site)) :
    read background = -strength := by
  have h := congrArg read balance
  simp [ho, hv, hs, hx] at h
  linarith

assert_no_sorry leg_difference
assert_no_sorry required_background

/-- Three equal normal coordinates guarantee an intermediate zero normal
    acceleration irrespective of the two positive sampling intervals. -/
theorem zero_normal {a b c : ℝ} (ab : a < b) (bc : b < c)
    (f : ℝ → ℝ) (hf : Continuous f) (hd : Continuous (deriv f))
    (hab : f a = f b) (hbc : f b = f c) :
    ∃ z ∈ Set.Ioo a c, deriv (deriv f) z = 0 := by
  obtain ⟨u, hu, hfu⟩ := exists_deriv_eq_zero ab hf.continuousOn hab
  obtain ⟨v, hv, hfv⟩ := exists_deriv_eq_zero bc hf.continuousOn hbc
  obtain ⟨z, hz, hz0⟩ := exists_deriv_eq_zero (hu.2.trans hv.1) hd.continuousOn
    (hfu.trans hfv.symm)
  exact ⟨z, ⟨hu.1.trans hz.1, hz.2.trans hv.2⟩, hz0⟩

/-- The blank triple eliminates any constant normal background. The funded
    triple must then reach the source height on the same stationary ruler. -/
theorem reaches_source_height {a b c p q r B H : ℝ}
    (ab : a < b) (bc : b < c) (pq : p < q) (qr : q < r)
    (blank body gain : ℝ → ℝ)
    (fb : Continuous blank) (db : Continuous (deriv blank))
    (fo : Continuous body) (do' : Continuous (deriv body))
    (s₁ : blank a = blank b) (s₂ : blank b = blank c)
    (t₁ : body p = body q) (t₂ : body q = body r)
    (vacant : ∀ z ∈ Set.Ioo a c, deriv (deriv blank) z = B)
    (positive : ∀ z ∈ Set.Ioo p r, 0 < gain z)
    (funded : ∀ z ∈ Set.Ioo p r,
      deriv (deriv body) z = B + gain z * (H - body z)) :
    ∃ z ∈ Set.Ioo p r, body z = H := by
  obtain ⟨x, hx, hv⟩ := zero_normal ab bc blank fb db s₁ s₂
  obtain ⟨y, hy, hf⟩ := zero_normal pq qr body fo do' t₁ t₂
  have hB : B = 0 := (vacant x hx).symm.trans hv
  have e := funded y hy
  rw [hf, hB, zero_add] at e
  exact ⟨y, hy, (sub_eq_zero.mp ((mul_eq_zero.mp e.symm).resolve_left
    (ne_of_gt (positive y hy)))).symm⟩

assert_no_sorry zero_normal
assert_no_sorry reaches_source_height

/-- Normal to the span of the initial displacement, velocity and background
    directions, Newton's equation reduces to y'' = -k(t)y. A bounded k on
    the flight and zero initial data force this component to stay zero. -/
theorem stays_in_force_span (y v k : ℝ → ℝ) (a b K : ℝ)
    (hK : 1 ≤ K)
    (hy : Continuous y) (hv : Continuous v)
    (yp : ∀ t ∈ Set.Ico a b, HasDerivAt y (v t) t)
    (vp : ∀ t ∈ Set.Ico a b, HasDerivAt v (-k t * y t) t)
    (hk : ∀ t ∈ Set.Ico a b, |k t| ≤ K)
    (y₀ : y a = 0) (v₀ : v a = 0) :
    ∀ t ∈ Set.Icc a b, y t = 0 := by
  let f : ℝ → ℝ × ℝ := fun t => (y t, v t)
  let fp : ℝ → ℝ × ℝ := fun t => (v t, -k t * y t)
  have fc : ContinuousOn f (Set.Icc a b) := (hy.prodMk hv).continuousOn
  have fd : ∀ t ∈ Set.Ico a b, HasDerivWithinAt f (fp t) (Set.Ici t) t := by
    intro t ht
    exact ((yp t ht).prodMk (vp t ht)).hasDerivWithinAt
  have init : f a = 0 := by simp [f, y₀, v₀]
  have bound : ∀ t ∈ Set.Ico a b, ‖fp t‖ ≤ K * ‖f t‖ := by
    intro t ht
    simp only [fp, f, Prod.norm_def, Real.norm_eq_abs, abs_mul, abs_neg]
    apply max_le
    · calc |v t| ≤ max |y t| |v t| := le_max_right _ _
           _ ≤ K * max |y t| |v t| :=
              le_mul_of_one_le_left (le_trans (abs_nonneg _) (le_max_right _ _)) hK
    · exact mul_le_mul (hk t ht) (le_max_left _ _) (abs_nonneg _) (by linarith)
  intro t ht
  exact congrArg Prod.fst
    (eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right fc fd init bound t ht)

assert_no_sorry stays_in_force_span

end OPH.SurveyedFlightDifference
