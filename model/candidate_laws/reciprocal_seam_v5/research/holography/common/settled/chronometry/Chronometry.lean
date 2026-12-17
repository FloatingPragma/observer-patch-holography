import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Two competing local detectors and the radial optical timing test.
The geometric hypotheses are conditional calibrations of the same readings. -/
namespace V5Common.Chronometry

/-- The number of single-reversal words detected at the first late bin. -/
def words (d e : ℕ) := d - (if e = 1 then 1 else 0)

/-- Even on unbounded lines there is just one ambiguous ordered pair of ratios. -/
theorem invert {u v i j : ℕ} (hu : 0 < u) (hv : 0 < v) (hi : 0 < i) (hj : 0 < j)
    (left : words u v = words i j) (right : words v u = words j i) :
    (u = i ∧ v = j) ∨
    (u = 1 ∧ v = 2 ∧ i = 2 ∧ j = 1) ∨
    (u = 2 ∧ v = 1 ∧ i = 1 ∧ j = 2) := by
  unfold words at left right
  split_ifs at left right <;> omega

/-- The two independent inverse sender scales p,q absorb arbitrary origins.
    Combine one marker's readings in the *same* optical units. -/
theorem eliminate {p q a b c s z X Y ε : ℝ} (hp : 0 < p) (hq : 0 < q)
    (left : |3+z-X| ≤ ε) (right : |3-z-Y| ≤ ε)
    (hx : p*X = a+s+c) (hy : q*Y = b-s+c) :
    |3*(p-q)+(p+q)*z-(a-b)-2*s| ≤ (p+q)*ε := by
  rw [abs_le] at left right ⊢
  have h₁ := mul_le_mul_of_nonneg_left left.1 hp.le
  have h₂ := mul_le_mul_of_nonneg_left left.2 hp.le
  have h₃ := mul_le_mul_of_nonneg_left right.1 hq.le
  have h₄ := mul_le_mul_of_nonneg_left right.2 hq.le
  constructor <;> linarith

/-- Symmetrize the two marker positions at a common absolute displacement. -/
theorem symmetry {a t z s r ε : ℝ}
    (right : |a+t*z-2*s| ≤ t*ε) (left : |a-t*z-2*r| ≤ t*ε) :
    |t*z-(s-r)| ≤ t*ε := by
  rw [abs_le] at left right ⊢
  constructor <;> linarith

/-- The inner and outer half-spans give a necessary uniform clock error. -/
theorem optical_bound {t u v ρ ε : ℝ}
    (ht : 0 < t) (hρ : 1 ≤ ρ) (wider : (1+ρ)*u ≤ v)
    (inner : |t*1-u| ≤ t*ε) (outer : |t*2-v| ≤ t*ε) :
    (ρ-1)/(ρ+2) ≤ ε := by
  rw [abs_le] at inner outer
  apply (div_le_iff₀ (by linarith : 0 < ρ+2)).2
  apply (mul_le_mul_iff_right₀ ht).mp
  have h := mul_le_mul_of_nonneg_left inner.2 (by linarith : 0 ≤ 1+ρ)
  linarith

/-- Equality for a centred static chart with matched clocks and a common offset. -/
theorem optimum {ρ : ℝ} (h : 1 ≤ ρ) :
    1-3/(ρ+2) = (ρ-1)/(ρ+2) ∧ 3/(ρ+2)*(1+ρ)-2 = (ρ-1)/(ρ+2) := by
  have he : ρ+2 ≠ 0 := by linarith
  constructor <;> field_simp <;> ring

end V5Common.Chronometry
