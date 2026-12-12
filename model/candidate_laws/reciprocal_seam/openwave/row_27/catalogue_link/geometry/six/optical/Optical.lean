import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Local timing comparisons and first-order area conversion.
The ray, transverse area, lapse and radial expansion inputs are conditional. -/
namespace ReciprocalSeam.Optical
set_option autoImplicit false
noncomputable section

def mixed (ij i j o : ℝ) := ij-i-j+o

theorem removeEnds (ij i j o a b c d : ℝ) :
    mixed (ij+a+b) (i+a+d) (j+c+b) (o+c+d) = mixed ij i j o := by
  unfold mixed
  ring

/-- Ratio of the second to the first nonzero tap after a filter. -/
theorem filter (a b f g : ℝ) (ha : a ≠ 0) (hf : f ≠ 0) :
    (f*b+g*a)/(f*a) = b/a+g/f := by
  rw [div_eq_iff (mul_ne_zero hf ha), add_mul, mul_left_comm (b/a),
      div_mul_cancel₀ _ ha, ← mul_assoc, div_mul_cancel₀ _ hf]

theorem rank (a b c d : ℝ) (ha : |a-19/18| ≤ 1/3) (hd : |d-19/18| ≤ 1/3)
    (hb : |b| ≤ 1/3) (hc : |c| ≤ 1/3) : 2/5 < a*d-b*c := by
  have h₁ : 13/18 ≤ a := by linarith [(abs_le.mp ha).1]
  have h₂ : 13/18 ≤ d := by linarith [(abs_le.mp hd).1]
  have h₃ := mul_le_mul h₁ h₂ (by norm_num) (by linarith)
  have h₄ := mul_le_mul hb hc (abs_nonneg _) (by norm_num)
  rw [← abs_mul] at h₄
  linarith [(abs_le.mp h₄).2]

/-- Conversion at linear order, in units of the blank area.
r is the fractional optical area slope at fixed optical radius.
u is the rim minus centre lapse slope. The radial moment factors 1/5
and 3/5 require separately controlled small-ball expansions. -/
theorem area (r u : ℝ) :
    let surface := r + 2*u
    let volume := 3*r/5 + 9*u/5
    surface - 2*volume/3 = (3*surface - 2*u)/5 := by
  dsimp
  ring

/-- R_h = R_opt - 4 Δln N at first order about flat space. -/
theorem sign (curv lap R : ℝ) :
    let u := lap*R^2/6
    let surface := -curv*R^2/18 + 2*u
    (3*surface-2*u)/5 = -(curv-4*lap)*R^2/30 := by
  dsimp
  ring

theorem errors (a b n m e f g h : ℝ)
    (ha : |a-b| ≤ e) (hn : |n-m| ≤ f) (hr : |h| ≤ g) :
    |(3*a-2*n)/5-((3*b-2*m)/5+h)| ≤ (3*e+2*f)/5+g := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp ha
  obtain ⟨h₃,h₄⟩ := abs_le.mp hn
  obtain ⟨h₅,h₆⟩ := abs_le.mp hr
  apply abs_le.mpr
  constructor <;> linarith

/-- The two-shell volume rule integrates arbitrary quadratic profiles in
    squared radius, including the first higher-order correction. -/
theorem twoShells (a b c : ℝ) :
    (7*(a+3*b/7+9*c/49)+3*(a+b+c))/10 = a+3*b/5+3*c/7 := by
  ring

theorem bump (r : ℝ) :
    -2/3*(7/10*3*(3*r^2/7)*(1-3/7)) = -12*r^2/35 := by ring

assert_no_sorry twoShells
assert_no_sorry bump
assert_no_sorry removeEnds
assert_no_sorry filter
assert_no_sorry rank
assert_no_sorry area
assert_no_sorry sign
assert_no_sorry errors
end
end ReciprocalSeam.Optical
