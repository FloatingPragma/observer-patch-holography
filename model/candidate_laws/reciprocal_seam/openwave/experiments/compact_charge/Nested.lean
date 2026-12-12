import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Comparisons between two groups of observers. Inputs include bounds on
the two relative entropies, a radius ratio test, and the combined error
of assigning a measured slope to a compact positive ball response.
The relative entropy inequalities and physical identification are inputs.
-/

namespace OPH.CompactCharge
set_option autoImplicit false

/-- The derivative of information carried about a binary preparation.
The two arms enter the reference with weights 1-t and t. -/
theorem bounds {d₀ d₁ l₀ l₁ u₀ u₁ : ℝ}
    (h₀ : l₀ ≤ d₀) (h₁ : l₁ ≤ d₁) (k₀ : d₀ ≤ u₀) (k₁ : d₁ ≤ u₁) :
    l₁ - u₀ ≤ d₁ - d₀ ∧ d₁ - d₀ ≤ u₁ - l₀ :=
  ⟨sub_le_sub h₁ k₀, sub_le_sub k₁ h₀⟩

/-- Recover arm costs from the information and its slope. -/
theorem recover {d₀ d₁ t info slope : ℝ}
    (hi : info = (1-t)*d₀ + t*d₁) (hs : slope = d₁ - d₀) :
    d₀ = info - t*slope ∧ d₁ = info + (1-t)*slope := by
  rw [hi, hs]
  constructor <;> ring

/-- Place the factor π in M and I. The second radial moment I of a
nonnegative compact source is nonnegative in a common radial calibration. -/
noncomputable def ball (M I r : ℝ) := r*M - I/r

theorem growth {M I a b : ℝ} (ha : 0 < a) (hab : a ≤ b) (hI : 0 ≤ I) :
    b * ball M I a ≤ a * ball M I b := by
  have hb : 0 < b := lt_of_lt_of_le ha hab
  have hi : 0 ≤ I/a := div_nonneg hI ha.le
  have h : a * (I/b) ≤ b * (I/a) :=
    (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left hI ha hab) ha.le).trans
      (mul_le_mul_of_nonneg_right hab hi)
  unfold ball
  linarith

/-- Smallest combined error that this test alone requires. It allows the
two groups to report different readings and to carry different errors. -/
theorem allowance {M I a b lo hi sa sb ea eb : ℝ}
    (ha : 0 < a) (hab : a ≤ b) (hI : 0 ≤ I)
    (la : lo ≤ sa) (ub : sb ≤ hi)
    (ca : sa - ea ≤ ball M I a) (cb : ball M I b ≤ sb + eb) :
    b*lo - a*hi ≤ b*ea + a*eb := by
  have h := growth (M := M) ha hab hI
  have left := mul_le_mul_of_nonneg_left
    ((show lo - ea ≤ sa - ea by linarith).trans ca) (ha.le.trans hab)
  have right := mul_le_mul_of_nonneg_left
    (cb.trans (show sb + eb ≤ hi + eb by linarith)) ha.le
  linarith

/-- A nonincreasing positive reading already fails at any larger radius. -/
theorem constant_fails {M I a b s : ℝ} (ha : 0 < a) (hab : a < b)
    (hI : 0 ≤ I) (hs : 0 < s) (ca : s ≤ ball M I a) (cb : ball M I b ≤ s) :
    False := by
  have h := allowance ha hab.le hI (le_refl s) (le_refl s)
    (ea := 0) (eb := 0) (by simpa using ca) (by simpa using cb)
  linarith [mul_lt_mul_of_pos_right hab hs]

/-- Donald's identity evaluated at mirrored mixtures. The two mixtures
have equal information when exchanging the preparations is a symmetry.
The variables d₀,d₁ are the two arm costs against the first mixture. -/
theorem mirror {t d₀ d₁ info reflected divergence : ℝ}
    (hi : info = (1-t)*d₀ + t*d₁) (sym : reflected = info)
    (loss : t*d₀ + (1-t)*d₁ = reflected + divergence) :
    divergence = (1-2*t)*(d₁-d₀) := by
  rw [sym, hi] at loss
  linarith

/-- Restricting a record can only decrease the mirrored divergence.
Below equal weights this orders the information slopes as well. -/
theorem restrict {t inner outer di do' : ℝ}
    (ht : t < 1/2) (hi : di = (1-2*t)*inner) (ho : do' = (1-2*t)*outer)
    (data : di ≤ do') : inner ≤ outer := by
  by_contra! h
  have p : 0 < 1-2*t := by linarith
  linarith [mul_lt_mul_of_pos_left h p]

assert_no_sorry mirror
assert_no_sorry restrict

assert_no_sorry bounds
assert_no_sorry recover
assert_no_sorry growth
assert_no_sorry allowance
assert_no_sorry constant_fails
end OPH.CompactCharge
