import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite information error and number of directions for GRAVITY_ENTROPY.md.
The flag and four labels have the same entropy as in Rim.lean. These
lemmas use neither an area-to-geometry identification nor a stress model.
-/
namespace Loom.GravityEntropy
noncomputable section
open Real

def entropy (p : ℝ) := -p*log p - (1-p)*log ((1-p)/4)
def loss (p : ℝ) := p*log (2*p) + (1-p)*log (2*(1-p))

private theorem term (p : ℝ) (hp : 0 < p) :
    p-1/2 ≤ p*log (2*p) ∧ p*log (2*p) ≤ p*(2*p-1) := by
  have h : 0 < 2*p := by linarith
  have l := log_le_sub_one_of_pos (one_div_pos.mpr h)
  rw [Real.log_div one_ne_zero h.ne', log_one] at l
  have a := mul_le_mul_of_nonneg_left l hp.le
  rw [mul_sub p (1/(2*p)) 1, show p*(1/(2*p)) = 1/2 by field_simp] at a
  exact ⟨by linarith, mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos h) hp.le⟩

theorem loss_bounds {p : ℝ} (hp : 0 < p) (hq : p < 1) :
    0 ≤ loss p ∧ loss p ≤ 4*(p-1/2)^2 := by
  have u := term p hp
  have v := term (1-p) (sub_pos.mpr hq)
  unfold loss
  constructor <;> linarith

theorem entropy_change {p : ℝ} (hp : 0 < p) (hq : p < 1) :
    entropy p - entropy (1/2) = -loss p - (p-1/2)*log 4 := by
  unfold entropy loss
  rw [show (1:ℝ)-1/2 = 1/2 by norm_num,
    log_div (sub_pos.mpr hq).ne' (by norm_num),
    log_div (show (1/2:ℝ) ≠ 0 by norm_num) (by norm_num),
    log_div one_ne_zero (by norm_num), log_one, log_mul (by norm_num) hp.ne',
    log_mul (by norm_num) (sub_pos.mpr hq).ne']
  ring

/-- p = 1/2 + k [s (qv - q₀w) + q R]. The reader's response remainder
R enters separately from the relative entropy loss. -/
theorem finite_error {p k s q v q₀ w R η α : ℝ}
    (hp : 0 < p) (hq : p < 1) (cal : η*α = k*s*log 4)
    (flag : p = 1/2 + k*(s*(q*v-q₀*w) + q*R)) :
    |entropy p - entropy (1/2) + η*(α*(q*v-q₀*w))| ≤
      4*(p-1/2)^2 + |k*q*R*log 4| := by
  have h := loss_bounds hp hq
  rw [entropy_change hp hq, ← mul_assoc, cal]
  have eq : -loss p - (p-1/2)*log 4 + k*s*log 4*(q*v-q₀*w) =
      -(loss p + k*q*R*log 4) := by
    rw [flag]
    ring
  rw [eq, abs_neg]
  exact (abs_add_le _ _).trans
    (add_le_add (by rw [abs_of_nonneg h.1]; exact h.2) le_rfl)

/-- Each radius has a different calibrated gain, but the same exchange rate. -/
theorem common_gain {k h s α : ℝ} (hh : 0 < h) :
    k/h*s*h*log 4/α = k*s*log 4/α := by
  rw [mul_right_comm (k/h) s h, div_mul_cancel₀ _ hh.ne']

/-- Paired admissions symmetric in log q cancel the leading single-moment term. -/
theorem reciprocal {q₀ x y : ℝ} (hx : 0 < x) (hy : 0 < y) (h : x*y = q₀^2) :
    (x-q₀)^2/x = (y-q₀)^2/y := by
  field_simp
  linarith [congrArg (fun t => t*(x-y)) h]

/-- With isotropy, a rest and a gamma-two reading recover all components
of the residual diag(d,p,p,p). The two static-source weights are sharp. -/
theorem two_readings {d p ε : ℝ} (h₀ : |d| ≤ ε) (h₂ : |4*d+3*p| ≤ ε) :
    |p| ≤ 5*ε/3 ∧ |(d+3*p)/2| ≤ 2*ε := by
  rw [abs_le] at h₀ h₂
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem sharp :
    let d : ℝ := -1
    let p : ℝ := 5/3
    |d| = 1 ∧ |4*d+3*p| = 1 ∧ |(d+3*p)/2| = 2 := by
  norm_num

/-- One speed misses a nonzero isotropic residual, even for the static scalar. -/
theorem one_speed_blind (g : ℝ) (hg : 1 ≤ g) :
    ∃ d p : ℝ, g*d+(g-1)*p = 0 ∧ (d+3*p)/2 ≠ 0 := by
  exact ⟨g-1, -g, by ring, by linarith⟩

assert_no_sorry loss_bounds
assert_no_sorry entropy_change
assert_no_sorry finite_error
assert_no_sorry common_gain
assert_no_sorry reciprocal
assert_no_sorry two_readings
assert_no_sorry sharp
assert_no_sorry one_speed_blind

end
end Loom.GravityEntropy
