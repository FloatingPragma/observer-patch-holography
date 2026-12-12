import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Optical angular radii at matched radar range in a common static exterior.
The physical identifications and the two exterior equations are hypotheses. -/

namespace ReciprocalSeam.ReturnArea.Nested
open Set Filter Topology
noncomputable section
set_option autoImplicit false

def speed (x : ℝ) := (3*x-1/x)/2
def ratio (x : ℝ) := x*(1-x^2)/2

/-- x is the lapse with asymptotic normalization. c is its value at
the timing station. dr, dx are derivatives against radar distance. -/
theorem radial {x c r μ dr dx : ℝ} (hx : 0 < x) (hc : 0 < c) (hr : 0 < r)
    (lapse : x^2 = 1-2*μ/r) (range : dr = x^2/c)
    (dlapse : dx = μ*dr/(x*r^2)) :
    ratio x = μ*c/(c*r/x) ∧ c*(dr*x-r*dx)/x^2 = speed x := by
  have relation : μ = (1-x^2)*r/2 := by
    field_simp at lapse
    linarith
  rw [dlapse,range,relation]
  unfold ratio speed
  constructor <;> field_simp
  ring

/-- Above the photon sphere a larger scaled mass at smaller optical
angular radius means a smaller slope against optical distance. -/
theorem order {x y u v m n : ℝ} (hx : 0 < x) (hy : 0 < y)
    (outer : 1 < 3*x^2) (hu : 0 < u) (gap : u < v)
    (mass : 0 ≤ m) (rise : m < n)
    (low : ratio x = m/v) (high : ratio y = n/u) : speed y < speed x := by
  have less : ratio x < ratio y := by
    rw [low,high]
    exact (div_le_div_of_nonneg_left mass hu gap.le).trans_lt
      (div_lt_div_of_pos_right rise hu)
  have lt : y < x := by
    by_contra! h
    have h1 : 0 < x^2+x*y+y^2-1 := by
      nlinarith [mul_le_mul_of_nonneg_left h hx.le, mul_le_mul_of_nonneg_left h hy.le]
    have h2 := mul_nonneg (sub_nonneg.mpr h) h1.le
    unfold ratio at less
    nlinarith
  unfold speed
  linarith [one_div_lt_one_div_of_lt hy lt]

/-- If a continuous gap has positive slope wherever positive, its maximum
on any closed range with positive initial value occurs only at the far end. -/
theorem growing {g : ℝ → ℝ} {a b : ℝ} (ab : a < b) (c : ContinuousOn g (Icc a b))
    (start : 0 < g a)
    (s : ∀ r ∈ Ico a b, 0 < g r → ∃ d, 0 < d ∧ HasDerivAt g d r) :
    g a < g b := by
  have increase : ∀ r ∈ Ico a b, 0 < g r → ∃ z ∈ Icc a b, g r < g z := by
    intro r hr pos
    obtain ⟨d,hd,der⟩ := s r hr pos
    have up := der.tendsto_slope_zero_right.eventually (lt_mem_nhds hd)
    have win : ∀ᶠ t in 𝓝[>] (0 : ℝ), t ∈ Ioo 0 (b-r) :=
      Ioo_mem_nhdsGT (sub_pos.mpr hr.2)
    obtain ⟨t,⟨ht,hb⟩,h⟩ := (win.and up).exists
    refine ⟨r+t, ⟨by linarith [hr.1],by linarith⟩, ?_⟩
    change 0 < t⁻¹ * (g (r+t)-g r) at h
    exact sub_pos.mp (pos_of_mul_pos_right h (inv_pos.mpr ht).le)
  obtain ⟨r,hr,hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr ab.le) c
  obtain ⟨z,hz,hz'⟩ := increase a ⟨le_rfl,ab⟩ start
  have big := hz'.trans_le (hmax hz)
  rcases hr.2.eq_or_lt with h|h
  · exact h ▸ big
  obtain ⟨w,hw,hw'⟩ := increase r ⟨hr.1,h⟩ (start.trans big)
  exact False.elim (hw'.not_ge (hmax hw))

/-- The high branch can have an arbitrary interior radar delay.
Input the slope and normalization on the exterior alone. -/
theorem exterior {lo hi : ℝ → ℝ} {a b m n : ℝ} (ab : a < b)
    (mass : 0 ≤ m) (rise : m < n)
    (start : hi a < lo a) (c : ContinuousOn (lo-hi) (Icc a b))
    (law : ∀ r ∈ Ico a b, 0 < hi r ∧ ∃ x y, 0 < x ∧ 0 < y ∧ 1 < 3*x^2 ∧
        ratio x = m/lo r ∧ ratio y = n/hi r ∧
        HasDerivAt lo (speed x) r ∧ HasDerivAt hi (speed y) r) :
    lo a-hi a < lo b-hi b := by
  apply growing ab c (sub_pos.mpr start)
  intro r hr gap
  obtain ⟨hu,x,y,hx,hy,outer,low,high,dl,dh⟩ := law r hr
  exact ⟨_,sub_pos.mpr (order hx hy outer hu (sub_pos.mp gap) mass rise low high),dl.sub dh⟩

/-- At fixed optical volume R O = R D − 2 J, J' = D.
If R O = R² F − I for a constant flux F, the slope of D/R follows. -/
theorem volume {R D d F : ℝ} (hr : 0 < R)
    (differentiated : D + R*d - 2*D = 2*R*F) :
    (R*d-D)/R^2 = 2*F/R := by
  field_simp
  linarith

assert_no_sorry radial
assert_no_sorry order
assert_no_sorry growing
assert_no_sorry exterior
assert_no_sorry volume

end
end ReciprocalSeam.ReturnArea.Nested
