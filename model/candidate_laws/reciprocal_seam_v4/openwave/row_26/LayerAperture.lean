import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Fixed support and a common aperture parameter at both centres.
F and C are squared ranges. The range relation, aperture kernel and common
gain are inputs. No physical metric is selected by this algebra. -/

namespace ReciprocalSeam.LayerAperture
noncomputable section

variable {ι : Type*} (s : Finset ι) (q : ι → ℝ)

def reading (D : ι → ι → ℝ) (t : ℝ) (i : ι) : ℝ :=
  ∑ j ∈ s, (t - D i j) * q j

variable {F C : ι → ι → ℝ} {a : ℝ} {e : ι → ℝ}

/-- For parity signs e the extra distance term counts opposite layers.
The factorization itself needs no restriction on e. -/
theorem split_sum
    (layer : ∀ i j, C i j = a * F i j + (1-a) * (1-e i*e j)/2)
    (t : ℝ) (i : ι) :
    reading s q C t i = a * reading s q F t i +
      (1-a) * ((t-1/2) * (∑ j ∈ s, q j) + e i/2 * ∑ j ∈ s, e j*q j) := by
  simp only [reading, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  rw [layer]
  ring

/-- A translation removes the total-weight term. With zero alternating
moment even the change of aperture parameter between surveys is immaterial. -/
theorem balanced_shift
    (layer : ∀ i j, C i j = a * F i j + (1-a) * (1-e i*e j)/2)
    (balanced : ∑ j ∈ s, e j*q j = 0) (t u : ℝ) (i k : ι) :
    reading s q C t i - reading s q C t k =
      a * (reading s q F u i - reading s q F u k) := by
  rw [split_sum s q layer, split_sum s q layer, balanced]
  have shift : reading s q F t i - reading s q F t k =
      reading s q F u i - reading s q F u k := by
    unfold reading
    rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    ring
  rw [← shift]
  ring

section
variable [DecidableEq ι]

/-- Moving one unit from holder 4 to holder 3. -/
def move (y z j : ι) : ℝ := (if j = y then 1 else 0) - (if j = z then 1 else 0)

theorem moving_reading {y z : ι} (hy : y ∈ s) (hz : z ∈ s)
    (D : ι → ι → ℝ) (t : ℝ) (i : ι) :
    reading s (move y z) D t i = D i z - D i y := by
  simp [reading, move, mul_sub, Finset.sum_sub_distrib, hy, hz]

/-- x,y,z are holders 2,3,4 in order. Only four F entries are needed. -/
theorem moving_pair {x y z : ι} (hy : y ∈ s) (hz : z ∈ s)
    (layer : ∀ i j, C i j = a * F i j + (1-a) * (1-e i*e j)/2)
    (xy : F x y = 1) (xz : F x z = 3) (yy : F y y = 0) (yz : F y z = 1)
    (ex : e x = -1) (ey : e y = 1) (ez : e z = -1) (t : ℝ) :
    reading s (move y z) F t x = 2 ∧ reading s (move y z) F t y = 1 ∧
    reading s (move y z) C t x = 3*a-1 ∧ reading s (move y z) C t y = 1 := by
  simp only [moving_reading s hy hz, layer, xy, xz, yy, yz, ex, ey, ez]
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

end

/-- With a nonzero common gain within each survey (possibly different
between surveys), divide centre 2 by centre 3. -/
theorem gain_test {g h : ℝ} (hg : g ≠ 0) (hh : h ≠ 0) (a : ℝ) :
    g*2/(g*1) = 2 ∧ h*(3*a-1)/(h*1) = 3*a-1 ∧
      (g*2/(g*1) = h*(3*a-1)/(h*1) ↔ a = 1) := by
  have f : g*2/(g*1) = 2 := by field_simp
  have c : h*(3*a-1)/(h*1) = 3*a-1 := by field_simp
  refine ⟨f, c, ?_⟩
  rw [f, c]
  constructor <;> intro eq <;> linarith

/-- Zero total weight removes every constant term in the aperture kernel. -/
theorem zero_total (D : ι → ι → ℝ) (i : ι) (t : ℝ)
    (total : ∑ j ∈ s, q j = 0) :
    reading s q D t i = -(∑ j ∈ s, D i j * q j) := by
  simp only [reading, sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, total,
    mul_zero, zero_sub]

/-- Within one appointment the two centres have opposite signed responses.
Each fixed baseline cancels, as does a common additive change between arms. -/
theorem paired_difference (g₃ g₄ u v b₃ b₄ plus minus : ℝ) :
    ((g₃*u+b₃+plus)-(g₃*v+b₃+minus)) -
    ((-g₄*u+b₄+plus)-(-g₄*v+b₄+minus)) = (g₃+g₄)*(u-v) := by ring

/-- Two calibrated profiles with one common effective gain. The four
response laws are hypotheses. Identification uses nonzero readings only. -/
theorem pressure_check {g k p X₀ X₂ Y₀ Y₂ : ℝ}
    (x0 : X₀ = g*(k+p)) (x2 : X₂ = -(3*a-1)*X₀)
    (y0 : Y₀ = 3*a*g*k) (y2 : Y₂ = 3*a*g*(k+p)) :
    Y₂ = X₀-X₂ ∧ (X₀ ≠ 0 → Y₂/(3*X₀) = a) ∧
      (Y₀ ≠ 0 → (Y₂-Y₀)/Y₀ = p/k) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [x2, x0, y2]
    ring
  · intro hx
    apply (div_eq_iff (mul_ne_zero (by norm_num) hx)).mpr
    rw [x0, y2]
    ring
  · intro hy
    have hk : k ≠ 0 := fun h => hy (by rw [y0, h, mul_zero])
    apply (div_eq_div_iff hy hk).mpr
    rw [y0, y2]
    ring

assert_no_sorry split_sum
assert_no_sorry balanced_shift
assert_no_sorry moving_reading
assert_no_sorry moving_pair
assert_no_sorry gain_test
assert_no_sorry zero_total
assert_no_sorry paired_difference
assert_no_sorry pressure_check

end
end ReciprocalSeam.LayerAperture
