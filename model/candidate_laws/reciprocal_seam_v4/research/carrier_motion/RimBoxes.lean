import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional on a measured placement and a fixed registered cut,
each holder of the transported letter reads one of three colours.
The displacements x,y,z below are unsigned and rounded to the grid. -/
namespace ReciprocalSeamV4.RimBoxes

def outside (a b c x y z : ℝ) := a*b*c - (a-x)*(b-y)*(c-z)

def surface (a b c : ℝ) := 2*(a*b+b*c+c*a)

def triple (a b c x y z : ℝ) :=
  outside a b c x y z + outside c a b x y z + outside b c a x y z

theorem scan (a b c x y z : ℝ) :
    2 * triple a b c x y z =
    (x+y+z)*surface a b c - 2*(x*y+y*z+z*x)*(a+b+c) + 6*x*y*z := by
  unfold triple outside surface
  ring

/-- With the same volume the same divisor 3V converts both totals to
fractions. Equal edge sum cancels the quadratic term without any
isotropy assumption about the pulse. -/
theorem contrast (a b c d e f x y z : ℝ) (edges : a+b+c = d+e+f) :
    2 * (triple a b c x y z - triple d e f x y z) =
    (x+y+z)*(surface a b c - surface d e f) := by
  rw [mul_sub, scan, scan, edges]
  ring

theorem saturated (p l : ℝ) : (1-p)*l + p*l = l := by ring

/-- A fixed incidence of eligible transfers is essential. -/
theorem conditioned {I : Type*} [Fintype I] (p u y : I → ℝ)
    (hp : ∀ i, 0 < p i) :
    ∑ i, p i * (u i / p i * y i) = ∑ i, u i * y i := by
  apply Finset.sum_congr rfl
  intro i _
  rw [← mul_assoc, mul_div_cancel₀ _ (hp i).ne']

/-- At every reported centre an outside answer for E implies one for B.
This survives every nonnegative choice of centre weights. -/
theorem centre_bound {I : Type*} [Fintype I] (p b e : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (h : ∀ i, e i ≤ b i)
    (B E r : ℝ) (he : E - r ≤ ∑ i, p i * e i)
    (hb : ∑ i, p i * b i ≤ B + r) : E-B ≤ 2*r := by
  have ord : ∑ i, p i * e i ≤ ∑ i, p i * b i :=
    Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (h i) (hp i))
  linarith

/-- First derivative of outside volume at flat space. The independent
geometric input fixes the area derivative at fixed proper volume. -/
theorem lens_derivative (r t π₀ : ℝ) (hr : r ≠ 0) :
    2*π₀*(-r^4*t/5 + r^2*t^3/3 - 2*t^5/15) =
    (-4*π₀*r^4/5) * (t/2*(1-(t/r)^2)*(1-2*(t/r)^2/3)) := by
  field_simp
  ring

/-- A geometry calibration over the same arms gives the requisite
one-sided inequality for the averaged exterior word. -/
theorem contour {I : Type*} [Fintype I] (p y z : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (A B g : ℝ) (hg : 0 ≤ g)
    (h : B ≤ A → ∀ i, y i ≤ z i)
    (gain : g*(∑ i, p i * z i) < g*(∑ i, p i * y i)) : A < B := by
  apply lt_of_not_ge
  intro hab
  have le : ∑ i, p i * y i ≤ ∑ i, p i * z i :=
    Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (h hab i) (hp i))
  exact (not_lt_of_ge (mul_le_mul_of_nonneg_left le hg)) gain

/-- Compare the source interior to a lower bound on its exterior at
the reference area. There is no saturation assumption on this lemma. -/
theorem interior_prediction (A₀ A₁ s q floor cap drift budget : ℝ)
    (ceiling : s + q ≤ cap + drift)
    (survival : A₀ ≤ A₁ → floor - budget ≤ q)
    (measured : cap + drift + budget < s + floor) : A₁ < A₀ := by
  apply lt_of_not_ge
  intro h
  linarith [survival h]

/-- If the measured register itself is saturated, its slope converts
the same test into a signed area estimate. -/
theorem signed_area (A₀ A₁ s q floor cap slope : ℝ)
    (saturated : s + q = cap)
    (transfer : q - floor = slope * (A₁-A₀)) :
    s + floor - cap = slope * (A₀-A₁) := by
  rw [show A₀-A₁ = -(A₁-A₀) by ring, mul_neg, ← transfer, ← saturated]
  ring

/-- A finite chord list, with incoming flux weights f. Each chord
contributes its length to the sampling weight of interior positions,
and only its final t units have an exterior endpoint. -/
theorem correct_chords {I : Type*} [Fintype I] (f L t : I → ℝ)
    (hl : ∀ i, 0 < L i) (ht : ∀ i, 0 < t i) :
    ∑ i, f i * L i * (t i / L i) / t i = ∑ i, f i := by
  apply Finset.sum_congr rfl
  intro i _
  have hu := (hl i).ne'
  have hv := (ht i).ne'
  field_simp

/-- The calibrated short-chord loss r can be charged directly against
the old exterior record. A common absolute volume unit is unnecessary
at equal volumes. -/
theorem chord_floor (A₀ A₁ k r q₀ q₁ : ℝ)
    (hk : 0 ≤ k) (hr : r ≤ 1)
    (upper : q₀ ≤ k * A₀) (lower : (1-r) * (k * A₁) ≤ q₁)
    (area : A₀ ≤ A₁) : (1-r) * q₀ ≤ q₁ := by
  exact (mul_le_mul_of_nonneg_left
    (upper.trans (mul_le_mul_of_nonneg_left area hk)) (sub_nonneg.mpr hr)).trans lower

theorem chord_average {I : Type*} [Fintype I] (p r q₀ q₁ : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (bound : ∀ i, (1 - r i) * q₀ i ≤ q₁ i) :
    (∑ i, p i * q₀ i) - (∑ i, p i * (r i * q₀ i)) ≤ ∑ i, p i * q₁ i := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_sub, ← one_sub_mul]
  exact mul_le_mul_of_nonneg_left (bound i) (hp i)

/-- A uniform eight-label blank has four, two, one, one exterior
extensions. The score distinguishes classes by their blank surprise. -/
theorem eight_loss (p₀ p₁ p₂ p₃ exchange : ℝ)
    (total : p₀+p₁+p₂+p₃ = 1)
    (scale : 32*(p₁+2*p₂+2*p₃-3/4) = 9*exchange) :
    2*p₀+p₁ = (5/4)*(1-9*exchange/40) := by
  linarith

/-- The calibration loss and uncertainty in the end readings are both
charged against the predicted relative deficit. -/
theorem end_budget (a loss err r miss : ℝ) (hr : r < 1)
    (ratio_bound : (1-r)*a ≤ 1-loss+err+miss)
    (resolved : r+err+miss < loss) : a < 1 := by
  apply lt_of_mul_lt_mul_left _ (sub_nonneg.mpr hr.le : 0 ≤ 1-r)
  linarith

assert_no_sorry eight_loss
assert_no_sorry end_budget
/-- A curve between equatorial endpoints rising to height z has
Euclidean energy at least d^2+4*z^2. Lengths are divided by R.
The angular factor is at least 1-a*z^2. -/
theorem equator (d z a : ℝ) (hd : d^2 ≤ 4) (hz : z^2 ≤ 1)
    (ha : 0 ≤ a) (small : a ≤ 1/2) :
    d^2 ≤ (1-a*z^2)*(d^2+4*z^2) := by
  have h : a*(d^2 + 4*z^2) ≤ 4 := calc
    _ ≤ a*8 := mul_le_mul_of_nonneg_left (by linarith) ha
    _ ≤ 4 := by linarith
  linarith [mul_le_mul_of_nonneg_right h (sq_nonneg z)]

theorem same_volume (a : ℝ) :
    3 * (1/3 + a/3*(1/7-9/7/9)) = (1 : ℝ) := by ring

theorem across_pole (a : ℝ) :
    (1 + a*(1 - 9/7)) - 1 = 3 * ((1 - 2*a/21) - 1) := by ring

assert_no_sorry equator
assert_no_sorry same_volume
assert_no_sorry across_pole
assert_no_sorry correct_chords
assert_no_sorry chord_floor
assert_no_sorry chord_average
assert_no_sorry interior_prediction
assert_no_sorry signed_area
assert_no_sorry scan
assert_no_sorry contrast
assert_no_sorry saturated
assert_no_sorry conditioned
assert_no_sorry centre_bound
assert_no_sorry lens_derivative
assert_no_sorry contour

end ReciprocalSeamV4.RimBoxes
