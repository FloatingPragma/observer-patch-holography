import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One Thread contact. The identities hold for natural incoming loads,
in particular 0, 1 and 2. The left home wins when the bit is true.
Given the incoming pair, its outgoing load determines both outputs.
All probabilities condition on the information before that draw.
The entropy counts load outputs alone. Fairness on that conditioning
and a common pre-kick calibration across both choices are hypotheses.
-/

namespace Thread.Innovation
noncomputable section

def after (a b : ℕ) (w : Bool) := (a + b + (if w then 1 else 0)) / 2
def gain (a b : ℕ) (w : Bool) : ℝ := (after a b w : ℝ) - a
def m (a b : ℕ) : ℝ := ((b : ℝ) - a) / 2
def r (a b : ℕ) (w : Bool) := gain a b w - m a b

/-- Probability of the realized output after merging coincident
outcomes. The parameter p is the probability of a left win. -/
def mass (a b : ℕ) (p : ℝ) (w : Bool) :=
  (if after a b false = after a b w then 1-p else 0) +
  (if after a b true = after a b w then p else 0)

def surprise (a b : ℕ) (p : ℝ) (w : Bool) := -Real.log (mass a b p w)
def entropy (a b : ℕ) (p : ℝ) :=
  (1-p) * surprise a b p false + p * surprise a b p true

theorem split (a b : ℕ) :
    r a b false = -(((a+b)%2 : ℕ) : ℝ)/2 ∧
    r a b true = (((a+b)%2 : ℕ) : ℝ)/2 := by
  have l : 2 * after a b false + (a+b)%2 = a+b := by simp [after]; omega
  have u : 2 * after a b true = a+b + (a+b)%2 := by simp [after]; omega
  have lo : 2 * (after a b false : ℝ) + (((a+b)%2 : ℕ) : ℝ) = (a:ℝ)+b := by
    exact_mod_cast l
  have hi : 2 * (after a b true : ℝ) = (a:ℝ)+b + (((a+b)%2 : ℕ) : ℝ) := by
    exact_mod_cast u
  unfold r gain m
  constructor <;> linarith

theorem meanGain (a b : ℕ) : (gain a b false + gain a b true) / 2 = m a b := by
  have h := split a b
  unfold r at h
  linarith

theorem even (a b : ℕ) (h : (a+b)%2 = 0) (w : Bool) :
    r a b w = 0 ∧ mass a b (1/2) w = 1 := by
  have he : after a b false = after a b true := by simp [after]; omega
  have hr := split a b
  simp [h] at hr
  cases w <;> norm_num [mass, he, hr.1, hr.2]

theorem odd (a b : ℕ) (h : (a+b)%2 = 1) :
    r a b false = -(1/2) ∧ r a b true = 1/2 ∧
    ∀ w, mass a b (1/2) w = 1/2 := by
  have he : after a b false ≠ after a b true := by simp [after]; omega
  have hr := split a b
  norm_num [h] at hr
  refine ⟨hr.1, hr.2, ?_⟩
  intro w
  cases w <;> norm_num [mass, he, Ne.symm he]

theorem price (a b : ℕ) (w : Bool) :
    surprise a b (1/2) w = 48 * Real.log 2 * (r a b w ^ 2 / 12) := by
  unfold surprise
  by_cases h : (a+b)%2 = 0
  · obtain ⟨hr,hm⟩ := even a b h w
    rw [hm, hr]
    simp
  obtain ⟨hl,hu,hm⟩ := odd a b (by omega)
  rw [hm, Real.log_div (by norm_num) (by norm_num), Real.log_one]
  cases w <;> simp only [hl, hu] <;> ring

def work (c h g j : ℝ) := j * (2*c+j-h*g) / 12

/-- Evaluate the work polynomial at the conditional mean as a baseline.
That fractional gain need not be an allowed repair. -/
theorem fairWork (a b : ℕ) (w : Bool) (c h g : ℝ) :
    (work c h g (gain a b false) + work c h g (gain a b true)) / 2 -
      work c h g (m a b) = r a b w ^ 2 / 12 := by
  have hm : m a b = (gain a b false + gain a b true) / 2 := (meanGain a b).symm
  unfold work r
  rw [hm]
  cases w <;> ring

/-- Under a fair draw the two realized surprises agree, so their
expectation gives the same price as each of the realized outcomes. -/
theorem entropyWork (a b : ℕ) (c h g : ℝ) :
    entropy a b (1/2) = 48 * Real.log 2 *
      ((work c h g (gain a b false) + work c h g (gain a b true)) / 2 -
        work c h g (m a b)) := by
  unfold entropy
  rw [price, price, fairWork a b true, (split a b).1, (split a b).2]
  ring

/-- If the gradient depends on the fresh choice, subtract each
branch's own baseline. The correction need not cancel. In particular
check the opening step when current offers also set the links. -/
theorem varyingGradient (a b : ℕ) (c h g₀ g₁ : ℝ) :
    ((work c h g₀ (gain a b false) - work c h g₀ (m a b)) +
     (work c h g₁ (gain a b true) - work c h g₁ (m a b))) / 2 =
      r a b true ^ 2 / 12 - h * r a b true * (g₁-g₀) / 24 := by
  unfold work r
  rw [← meanGain]
  ring

/-- A calibrated detector returns J plus noise. Removing the last term
in expectation requires zero mean noise conditional on the result,
or an independent justification that the cross moment vanishes. -/
theorem detector (a b : ℕ) (w : Bool) (noise : ℝ) :
    r a b w * (gain a b w + noise - m a b) / 12 =
      r a b w ^ 2 / 12 + r a b w * noise / 12 := by
  unfold r
  ring

/-- Forcing a left win on the 01 pair keeps the squared residual
around the fair baseline while removing all load uncertainty. -/
theorem forced :
    mass 0 1 1 true = 1 ∧ entropy 0 1 1 = 0 ∧ r 0 1 true ^ 2 = 1/4 := by
  norm_num [entropy, surprise, mass, r, gain, m, after]

assert_no_sorry split
assert_no_sorry meanGain
assert_no_sorry even
assert_no_sorry odd
assert_no_sorry price
assert_no_sorry fairWork
assert_no_sorry entropyWork
assert_no_sorry varyingGradient
assert_no_sorry detector
assert_no_sorry forced

end
end Thread.Innovation
