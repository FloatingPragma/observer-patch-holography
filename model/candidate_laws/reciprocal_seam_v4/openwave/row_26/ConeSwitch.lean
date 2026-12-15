import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Conditional angular comparison for one fixed reported bearing.
x is the cosine of its auxiliary tilt and y the cosine of the respondent's
separation from the tilted bearing. The four polynomials use the first three
azimuthal cosine moments 0, 1/2, 0. The continuous angular law, physical
bearing calibration, light propagation and clock remain separate premises. -/

namespace ReciprocalSeam.ConeSwitch

noncomputable def density (d : ℕ) (x y : ℝ) : ℝ :=
  match d with
  | 1 => 1
  | 2 => 1-x*y
  | 3 => 3/4*((1-x*y)^2+(1-x^2)*(1-y^2)/2)
  | 4 => ((1-x*y)^3+3*(1-x*y)*(1-x^2)*(1-y^2)/2)/2
  | _ => 0

noncomputable def switched (d : ℕ) (p a b y : ℝ) : ℝ :=
  p*density d a y+(1-p)*density d b y

/-- The same fair choice gives uniform relative density, including at y=1. -/
theorem fair {a : ℝ} (h : a^2 = 1/3) (y : ℝ) :
    switched 1 (1/2) a (-a) y = 1 ∧ switched 2 (1/2) a (-a) y = 1 ∧
    switched 3 (1/2) a (-a) y = 1 ∧ switched 4 (1/2) a (-a) y = 1 := by
  simp only [switched, density]
  refine ⟨?_, ?_, ?_, ?_⟩
  · norm_num
  · ring
  · linear_combination ((9*y^2-3)/8)*h
  · linear_combination ((9*y^2-3)/4)*h

theorem feasible : ∃ a : ℝ, 0 < a ∧ a < 1 ∧ a^2 = 1/3 := by
  have h := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 1/3)
  exact ⟨_, Real.sqrt_pos.mpr (by norm_num), by nlinarith [h], h⟩

/-- No deterministic polar tilt works even just at the forward limit. -/
theorem one_fails (x : ℝ) :
    ¬ (density 2 x 1 = 1 ∧ density 3 x 1 = 1) := by
  rintro ⟨h, g⟩
  simp only [density] at h g
  rw [show x = 0 by linarith] at g
  norm_num at g

/-- Necessity uses only the forward coefficient separately for d=2,3,4.
The law must use the same two choices and weight independently of d.
No uniqueness for a restricted mixture or for more nodes is asserted. -/
theorem unique_two {a b p : ℝ} (h₂ : switched 2 p a b 1 = 1)
    (h₃ : switched 3 p a b 1 = 1) (h₄ : switched 4 p a b 1 = 1) :
    p = 1/2 ∧ b = -a ∧ a^2 = 1/3 := by
  simp only [switched, density] at h₂ h₃ h₄
  have m₁ : p*a+(1-p)*b = 0 := by linear_combination -h₂
  have m₂ : p*a^2+(1-p)*b^2 = 1/3 := by linear_combination (4/3)*h₃+2*m₁
  have m₃ : p*a^3+(1-p)*b^3 = 0 := by linear_combination -2*h₄-3*m₁+3*m₂
  have prod : a*b = -(1/3) := by linear_combination (a+b)*m₁-m₂
  have opp : b = -a := by linear_combination 3*m₃-3*(a+b)*m₂+3*a*b*m₁
  have sq : a^2 = 1/3 := by linear_combination a*opp-prod
  rw [opp] at m₁
  refine ⟨?_, opp, sq⟩
  linear_combination (3*a/2)*m₁-3*(p-1/2)*sq

/-- Even the actual symmetric and mixed classes cannot share one tilt
at the forward limit. Equations are multiplied by 10 and 8 respectively. -/
theorem classes_one_fails (x : ℝ) :
    ¬ (1+2*density 2 x 1+3*density 3 x 1+4*density 4 x 1 = 10 ∧
       1+4*density 2 x 1+3*density 3 x 1 = 8) := by
  rintro ⟨s, m⟩
  simp only [density] at s m
  have bad : (1:ℝ) = 0 := by
    linear_combination ((3843*x-15436)/25370)*s +
      ((3416*x^2-14907*x+22772)/25370)*m
  exact one_ne_zero bad

/-- Full angular uniformity for the actual classes also forces the fair
pair. Only one extra coefficient, for the opposite mixed bearing, is used. -/
theorem classes_unique {a b p : ℝ}
    (s : 1+2*switched 2 p a b 1+3*switched 3 p a b 1+4*switched 4 p a b 1 = 10)
    (m : 1+4*switched 2 p a b 1+3*switched 3 p a b 1 = 8)
    (r : 1+4*switched 2 p a b (-1)+3*switched 3 p a b (-1) = 8) :
    p = 1/2 ∧ b = -a ∧ a^2 = 1/3 := by
  have h₂ : switched 2 p a b 1 = 1 := by
    simp only [switched, density] at m r ⊢
    linear_combination m/17-r/17
  have h₃ : switched 3 p a b 1 = 1 := by linear_combination m/3-(4/3)*h₂
  apply unique_two h₂ h₃
  linear_combination s/4-h₂/2-(3/4)*h₃

assert_no_sorry classes_one_fails
assert_no_sorry classes_unique
assert_no_sorry fair
assert_no_sorry feasible
assert_no_sorry one_fails
assert_no_sorry unique_two

end ReciprocalSeam.ConeSwitch
