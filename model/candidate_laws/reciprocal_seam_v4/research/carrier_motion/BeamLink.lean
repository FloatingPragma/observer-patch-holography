import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The matter comparison, a proposed bound on generalized entropy,
and the interpretation of a screen as proper area are distinct inputs. -/
namespace ReciprocalSeamV4.BeamLink

open Filter Topology

noncomputable def diff (a b c : ℝ) : ℝ := a-2*b+c

/-- The two positive weights at the ends reproduce the central
affine parameter −1/t of a generator in the reference. -/
theorem affineWeights (t h : ℝ) (a : t-h ≠ 0) (b : t ≠ 0) (c : t+h ≠ 0) :
    (t-h)*(-1/(t-h))+(t+h)*(-1/(t+h))=2*t*(-1/t) := by
  field_simp
  ring

/-- Shared initial data or a common unknown segment of the integral. -/
theorem early (t h u : ℝ) :
    diff (t-h-u) (t-u) (t+h-u) = 0 := by
  unfold diff
  ring

theorem left (t h u : ℝ) :
    diff 0 (t-u) (t+h-u) = h-(t-u) := by
  unfold diff
  ring

theorem right (t h u : ℝ) :
    diff 0 0 (t+h-u) = h-(u-t) := by
  unfold diff
  ring

noncomputable def moment (a h : ℝ) := h^2*a^3+h^4*a/2

/-- Both integrations use the flat cone modular kernel u³(t−u). -/
theorem radial (a h : ℝ) :
    diff ((a-h)^5/20) (a^5/20) ((a+h)^5/20) = moment a h := by
  unfold diff moment
  ring

theorem twoCaps (m n : ℝ) :
    (1-2*m+n) - (1+2*m+n) = -4*m := by ring

/-- A source of strength s. The two angular averages p and q differ by
−4m. For a top-hat cap m is the mean of the directional cosine. -/
theorem crossing (t h s m p q pi : ℝ) (caps : p-q= -4*m) :
    let F := fun x : ℝ => 2*pi*s*(p-q)*moment x h
    diff (F (t-h)) (F t) (F (t+h)) = t*(-48*pi*s*m*h^4) := by
  dsimp
  rw [caps]
  unfold diff moment
  ring

/-- A two-sided test at each triple of cuts. This inequality on the
actual observers' registers is a hypothesis, never an assigned value. -/
theorem secant (entropy area : ℝ → ℝ) (ds da η : ℝ)
    (bound : ∀ᶠ x in 𝓝 (0:ℝ), entropy x+η*area x ≤ 0)
    (blank : entropy 0+η*area 0=0)
    (s : HasDerivAt entropy ds 0) (a : HasDerivAt area da 0) :
    ds+η*da=0 := by
  have high : IsLocalMax (fun x => entropy x+η*area x) 0 := by
    exact bound.mono fun _ hx => hx.trans blank.ge
  exact high.hasDerivAt_eq_zero (s.add (a.const_mul η))

/-- The residual is the difference of the positive and negative
families of generalized secants, normalized by the central delay. -/
theorem response (a b c d e f g i j k l m η : ℝ)
    (aa : a+η*g=0) (bb : b+η*i=0) (cc : c+η*j=0)
    (dd : d+η*k=0) (ee : e+η*l=0) (ff : f+η*m=0) :
    diff a b c - diff d e f + η*(diff g i j - diff k l m)=0 := by
  unfold diff
  linarith

theorem residual (a b c d e f r : ℝ)
    (aa : |a|≤r) (bb : |b|≤r) (cc : |c|≤r)
    (dd : |d|≤r) (ee : |e|≤r) (ff : |f|≤r) :
    |diff a b c - diff d e f| ≤ 8*r := by
  obtain ⟨_,_⟩ := abs_le.mp aa
  obtain ⟨_,_⟩ := abs_le.mp bb
  obtain ⟨_,_⟩ := abs_le.mp cc
  obtain ⟨_,_⟩ := abs_le.mp dd
  obtain ⟨_,_⟩ := abs_le.mp ee
  obtain ⟨_,_⟩ := abs_le.mp ff
  unfold diff
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- A balanced non-vacuum preparation midway between the original arms.
A nonpositive secant for each arm bounds their difference by twice
the deficit at the midpoint. This need not be smaller than the drive. -/
theorem midpoint (a b : ℝ) (first : a ≤ 0) (second : b ≤ 0) :
    |a-b| ≤ 2*(-((a+b)/2)) := by
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem slack (s : ℝ) (positive : 0 < s) :
    -(3*s) ≤ 0 ∧ -s ≤ 0 ∧ -(3*s)-(-s) = -2*s ∧
    -((-(3*s)+(-s))/2) = 2*s := by
  exact ⟨by linarith,by linarith,by ring,by ring⟩

/-- A sufficient separate blank calibration of a binary area reader.
Stability of its conditional means under the drive is an independent input. -/
theorem binary (p z₀ z₁ dp u₀ u₁ : ℝ)
    (stable : (1-p)*u₀+p*u₁=0) :
    dp*(z₁-z₀)+(1-p)*u₀+p*u₁ = dp*(z₁-z₀) := by linarith

/-- At fixed neutral marginal, the change of the two conditional
means exactly cancels the response computed from the blank correlation. -/
theorem drift (q dq z₀ z₁ a b : ℝ)
    (fixed : (1-(q+dq))*a+(q+dq)*b=(1-q)*z₀+q*z₁) :
    (1-(q+dq))*(a-z₀)+(q+dq)*(b-z₁)=dq*(z₀-z₁) := by
  linarith

/-- A calibrated conditional contrast forces an area slope when the
weighted derivative of the conditional means is independently zero. -/
theorem transfer (q dq z₀ z₁ u₀ u₁ g slope : ℝ)
    (survey : slope=dq*(z₁-z₀)+(1-q)*u₀+q*u₁)
    (stable : (1-q)*u₀+q*u₁=0) (gap : z₀-z₁=g) :
    slope= -g*dq := by
  rw [survey, binary q z₀ z₁ dq u₀ u₁ stable, ← gap]
  ring

/-- The observed conditional active weight limits the gap of a
two-sector reader whatever its offset. -/
theorem sectors (a b x y k : ℝ) (bound : |x-y| ≤ k) :
    |((1-x)*a+x*b)-((1-y)*a+y*b)| ≤ k*|b-a| := by
  have eq : ((1-x)*a+x*b)-((1-y)*a+y*b)=(x-y)*(b-a) := by ring
  rw [eq,abs_mul]
  exact mul_le_mul_of_nonneg_right bound (abs_nonneg _)

assert_no_sorry drift
assert_no_sorry transfer
assert_no_sorry sectors
assert_no_sorry midpoint
assert_no_sorry slack
assert_no_sorry binary
assert_no_sorry affineWeights
assert_no_sorry early
assert_no_sorry left
assert_no_sorry right
assert_no_sorry radial
assert_no_sorry twoCaps
assert_no_sorry crossing
assert_no_sorry secant
assert_no_sorry response
assert_no_sorry residual
end ReciprocalSeamV4.BeamLink
