import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
An operational ruler for one calibrated real detector. Given preparation x
and question n, its reported value is Gaussian of mean 2⟪x,n⟫ and variance
1/s. Settings and noise precision are held fixed under differentiation.
If a trial is admitted with probability q independent of this displacement,
the blank has zero score. All information below is per offered trial.

The maximum requires the full unit question family (or the maximizing
question for this displacement). The ball uses E = ℝ³ and ℝ ⊕₂ E = ℝ⁴.
These implications do not establish the settings, their independence,
the law of admission, or a proper-length or proper-volume calibration.
-/

namespace Loom.Ruler

open MeasureTheory ProbabilityTheory
open scoped RealInnerProductSpace
noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {s q : ℝ}

/-- The part of the Gaussian log density depending on the preparation. -/
def logPart (s : ℝ) (x n : E) (y : ℝ) : ℝ :=
  (-s/2) * (y - 2 * ⟪x, n⟫)^2

theorem score {x : ℝ → E} {v : E} (hx : HasDerivAt x v 0) (n : E) (y : ℝ) :
    HasDerivAt (fun t => logPart s (x t) n y)
      ((2*s*⟪v,n⟫) * (y - 2*⟪x 0,n⟫)) 0 := by
  have h := (hx.inner ℝ (hasDerivAt_const (0 : ℝ) n)).const_mul 2
  convert (((hasDerivAt_const (0 : ℝ) y).sub h).pow 2).const_mul (-s/2) using 1
  simp
  ring

def information (s q : ℝ) (v n : E) := 4*s*q*⟪v,n⟫^2

/-- Integrate the squared score against the actual detector likelihood. -/
theorem gaussian_fisher (hs : 0 < s) (q : ℝ) {x : ℝ → E} {v : E}
    (hx : HasDerivAt x v 0) (n : E) :
    q * (∫ y, (deriv (fun t => logPart s (x t) n y) 0)^2
        ∂gaussianReal (2*⟪x 0,n⟫) (Real.toNNReal (1/s))) =
      information s q v n := by
  have m := variance_fun_id_gaussianReal (μ := 2*⟪x 0,n⟫)
    (v := Real.toNNReal (1/s))
  rw [variance_eq_integral measurable_id'.aemeasurable, integral_id_gaussianReal,
    Real.coe_toNNReal (1/s) (by positivity)] at m
  simp_rw [fun y => (score (s := s) hx n y).deriv, mul_pow]
  rw [integral_const_mul, m]
  unfold information
  field_simp
  ring

/-- Cauchy-Schwarz gives an upper bound even for a restricted question menu. -/
theorem bound (hs : 0 < s) (hq : 0 ≤ q) (v : E) {n : E} (hn : ‖n‖ = 1) :
    information s q v n ≤ 4*s*q*‖v‖^2 := by
  have h := abs_real_inner_le_norm v n
  rw [hn, mul_one] at h
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  simpa using pow_le_pow_left₀ (abs_nonneg _) h 2

/-- A unit witness covers the zero tangent as well. -/
theorem maximum (hs : 0 < s) (hq : 0 ≤ q) (v : E) {x : E} (hx : ‖x‖ = 1) :
    IsGreatest {a | ∃ n : E, ‖n‖ = 1 ∧ a = information s q v n}
      (4*s*q*‖v‖^2) := by
  constructor
  · by_cases hv : v = 0
    · exact ⟨x, hx, by simp [information, hv]⟩
    have hp := norm_pos_iff.mpr hv
    refine ⟨‖v‖⁻¹ • v, ?_, ?_⟩
    · rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hp), inv_mul_cancel₀ hp.ne']
    · unfold information
      rw [real_inner_smul_right, real_inner_self_eq_norm_sq]
      field_simp
  · rintro _ ⟨n, hn, rfl⟩
    exact bound hs hq v hn

/-- Continuous settings need only approximate one sign of each direction.
The support supremum need not be reached by a random finite sample. -/
theorem support_sup (hs : 0 < s) (hq : 0 ≤ q) (v : E) {x : E} (hx : ‖x‖ = 1)
    {A : Set E} (unit : ∀ n ∈ A, ‖n‖ = 1)
    (cover : ∀ n : E, ‖n‖ = 1 → n ∈ closure A ∨ -n ∈ closure A) :
    IsLUB (information s q v '' A) (4*s*q*‖v‖^2) := by
  constructor
  · rintro _ ⟨n, hn, rfl⟩
    exact bound hs hq v (unit n hn)
  · intro c hc
    have upper : closure A ⊆ {n | information s q v n ≤ c} := by
      apply closure_minimal
      · exact fun n hn => hc ⟨n, hn, rfl⟩
      · exact isClosed_le (by unfold information; fun_prop) continuous_const
    obtain ⟨n, hn, he⟩ := (maximum hs hq v hx).1
    rw [he]
    rcases cover n hn with pos | neg
    · exact upper pos
    · have hu : information s q v (-n) ≤ c := upper neg
      simpa [information, inner_neg_right] using hu

abbrev Ambient (E : Type*) := WithLp 2 (ℝ × E)

def point (u : E) : Ambient E := WithLp.toLp 2 (√(1-‖u‖^2), u)
def tangent (u v : E) : Ambient E :=
  WithLp.toLp 2 (-⟪u,v⟫ / √(1-‖u‖^2), v)

omit [InnerProductSpace ℝ E] in
theorem point_unit {u : E} (hu : ‖u‖^2 < 1) : ‖point u‖ = 1 := by
  have h : ‖point u‖^2 = 1 := by
    rw [WithLp.prod_norm_sq_eq_of_L2]
    change ‖√(1-‖u‖^2)‖^2 + ‖u‖^2 = 1
    rw [Real.norm_eq_abs, sq_abs, Real.sq_sqrt (by linarith)]
    ring
  nlinarith [norm_nonneg (point u)]

/-- Differentiate the actual hemisphere chart along any smooth preparation. -/
theorem point_derivative {u : ℝ → E} {v : E} (h : HasDerivAt u v 0)
    (hu : ‖u 0‖^2 < 1) :
    HasDerivAt (fun t => point (u t)) (tangent (u 0) v) 0 := by
  have hh : HasDerivAt (fun t => √(1-‖u t‖^2))
      (-⟪u 0,v⟫ / √(1-‖u 0‖^2)) 0 := by
    convert ((hasDerivAt_const (0 : ℝ) 1).sub h.norm_sq).sqrt
      (sub_pos.mpr hu).ne' using 1
    simp only [Pi.sub_apply]
    ring
  let L := (WithLp.prodContinuousLinearEquiv 2 ℝ ℝ E).symm.toContinuousLinearMap
  exact L.hasFDerivAt.comp_hasDerivAt 0 (hh.prodMk h)

theorem orthogonal {u : E} (hu : ‖u‖^2 < 1) (v : E) :
    ⟪point u, tangent u v⟫ = 0 := by
  rw [WithLp.prod_inner_apply]
  change (-⟪u,v⟫ / √(1-‖u‖^2)) * √(1-‖u‖^2) + ⟪u,v⟫ = 0
  have hp := Real.sqrt_pos.mpr (sub_pos.mpr hu)
  rw [div_mul_cancel₀ _ hp.ne', neg_add_cancel]

theorem ball (hs : 0 < s) (hq : 0 ≤ q) {u : E} (hu : ‖u‖^2 < 1) (v : E) :
    IsGreatest {a | ∃ n : Ambient E, ‖n‖ = 1 ∧ a = information s q (tangent u v) n}
      (4*s*q*(‖v‖^2 + ⟪u,v⟫^2 / (1-‖u‖^2))) := by
  have h : ‖tangent u v‖^2 = ‖v‖^2 + ⟪u,v⟫^2 / (1-‖u‖^2) := by
    rw [WithLp.prod_norm_sq_eq_of_L2]
    change ‖-⟪u,v⟫ / √(1-‖u‖^2)‖^2 + ‖v‖^2 = _
    rw [Real.norm_eq_abs, sq_abs, div_pow, neg_sq,
      Real.sq_sqrt (sub_pos.mpr hu).le, add_comm]
  rw [← h]
  exact maximum hs hq _ (point_unit hu)

/-- In radial and transverse displacements on the ball. -/
theorem polar (hs : 0 < s) (hq : 0 ≤ q) {w dw : E} (hw : ‖w‖ = 1)
    (hd : ⟪w,dw⟫ = 0) {r : ℝ} (hr : r^2 < 1) (dr : ℝ) :
    IsGreatest {a | ∃ n : Ambient E, ‖n‖ = 1 ∧
      a = information s q (tangent (r • w) (dr • w + r • dw)) n}
      (4*s*q*(dr^2 / (1-r^2) + r^2 * ‖dw‖^2)) := by
  have hu : ‖r • w‖^2 < 1 := by simpa [norm_smul, hw] using hr
  have h := ball hs hq hu (dr • w + r • dw)
  rw [norm_add_sq_real, inner_add_right] at h
  simp only [real_inner_smul_left, real_inner_smul_right, hd, real_inner_self_eq_norm_sq,
    norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, hw] at h
  convert h using 1
  have hp := sub_pos.mpr hr
  simp only [one_pow, mul_one, mul_zero, add_zero]
  field_simp
  ring

/-- At the stated separation, at most one target lies in this excluded cap. -/
theorem disjoint_caps {a b n : E} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (hn : ‖n‖ = 1)
    (hab : ⟪a,b⟫ = -1 / √5) :
    ¬ (⟪n,a⟫ ≤ -3/5 ∧ ⟪n,b⟫ ≤ -3/5) := by
  rintro ⟨h₁,h₂⟩
  have h := abs_real_inner_le_norm n (a+b)
  rw [hn, one_mul, inner_add_right, abs_le] at h
  have lower : 6/5 ≤ ‖a+b‖ := by linarith
  have upper := norm_add_sq_real a b
  rw [ha, hb, hab] at upper
  have hd : -1 / √5 < -1/3 := by
    apply (div_lt_iff₀ (by positivity : 0 < √5)).mpr
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]
  nlinarith

assert_no_sorry score
assert_no_sorry gaussian_fisher
assert_no_sorry bound
assert_no_sorry maximum
assert_no_sorry support_sup
assert_no_sorry point_unit
assert_no_sorry point_derivative
assert_no_sorry orthogonal
assert_no_sorry ball
assert_no_sorry polar
assert_no_sorry disjoint_caps

end
end Loom.Ruler
