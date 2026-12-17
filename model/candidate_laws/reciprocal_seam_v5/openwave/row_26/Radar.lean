import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One clock's radial radar test. Reciprocal propagation, calibrated
    interval ratios and the geodesic profile in the integrated radar
    coordinate are physical premises. The finite tests allow unequal spacings. -/
namespace V5World.Radar
noncomputable section

def speed (D : ℝ) := (D - 1) / (D + 1)

/-- D is the returned interval divided by the emitted interval. -/
theorem radarFactor {D : ℝ} (h : 0 < D) :
    1 - speed D ^ 2 = 4 * D / (1 + D) ^ 2 := by
  unfold speed
  rw [add_comm 1 D]
  field_simp
  ring

def profile (A B C H c s : ℝ) :=
  A - B / (s + c) - C * (s + c)^2 - H * (s + c)

def first (p : ℝ → ℝ) (x y : ℝ) := (p y - p x) / (y - x)
def second (p : ℝ → ℝ) (x y z : ℝ) := (first p y z - first p x y) / (z - x)
def third (p : ℝ → ℝ) (x y z w : ℝ) := (second p y z w - second p x y z) / (w - x)

variable {x y z w t c : ℝ} (A B C H : ℝ)

private theorem firstProfile (hx : 0 < x + c) (hxy : x < y) :
    first (profile A B C H c) x y =
      B / ((x+c)*(y+c)) - C * ((x+c)+(y+c)) - H := by
  have hy : 0 < y + c := by linarith
  unfold first profile
  apply (div_eq_iff (sub_pos.mpr hxy).ne').mpr
  field_simp
  ring

private theorem secondProfile (hx : 0 < x + c) (hxy : x < y) (hyz : y < z) :
    second (profile A B C H c) x y z =
      -B / ((x+c)*(y+c)*(z+c)) - C := by
  have hy : 0 < y + c := by linarith
  have hz : 0 < z + c := by linarith
  unfold second
  rw [firstProfile A B C H hy hyz, firstProfile A B C H hx hxy]
  apply (div_eq_iff (sub_pos.mpr (hxy.trans hyz)).ne').mpr
  field_simp
  ring

/-- Four readings eliminate every quadratic background. -/
theorem thirdProfile (hx : 0 < x + c) (hxy : x < y) (hyz : y < z) (hzw : z < w) :
    third (profile A B C H c) x y z w =
      B / ((x+c)*(y+c)*(z+c)*(w+c)) := by
  have hy : 0 < y + c := by linarith
  have hz : 0 < z + c := by linarith
  have hw : 0 < w + c := by linarith
  unfold third
  rw [secondProfile A B C H hy hyz hzw, secondProfile A B C H hx hxy hyz]
  apply (div_eq_iff (sub_pos.mpr ((hxy.trans hyz).trans hzw)).ne').mpr
  field_simp
  ring

theorem massSign (hx : 0 < x + c) (hxy : x < y) (hyz : y < z) (hzw : z < w) :
    let d := third (profile A B C H c) x y z w
    (0 < d ↔ 0 < B) ∧ (d = 0 ↔ B = 0) ∧ (d < 0 ↔ B < 0) := by
  have hp : 0 < (x+c)*(y+c)*(z+c)*(w+c) :=
    mul_pos (mul_pos (mul_pos hx (by linarith)) (by linarith)) (by linarith)
  dsimp only
  rw [thirdProfile A B C H hx hxy hyz hzw, lt_div_iff₀ hp, div_eq_iff hp.ne',
    div_lt_iff₀ hp, zero_mul]
  exact ⟨Iff.rfl, Iff.rfl, Iff.rfl⟩

/-- A fifth reading fixes the unknown offset whenever the pole is present.
    The denominator of the estimator is then provably nonzero. -/
theorem recoverOffset (hx : 0 < x + c) (hxy : x < y) (hyz : y < z)
    (hzw : z < w) (hwt : w < t) (hB : B ≠ 0) :
    let d := third (profile A B C H c) x y z w
    let e := third (profile A B C H c) y z w t
    d - e ≠ 0 ∧ c = (e*t - d*x) / (d - e) := by
  have hy : 0 < y + c := by linarith
  have hz : 0 < z + c := by linarith
  have hw : 0 < w + c := by linarith
  have ht : 0 < t + c := by linarith
  intro d e
  have hd : d ≠ 0 := fun hd₀ => hB ((massSign A B C H hx hxy hyz hzw).2.1.mp hd₀)
  have key : d * (x+c) = e * (t+c) := by
    unfold d e
    rw [thirdProfile A B C H hx hxy hyz hzw, thirdProfile A B C H hy hyz hzw hwt]
    field_simp
  have hne : d - e ≠ 0 := by
    intro heq
    rw [← sub_eq_zero.mp heq] at key
    have := mul_left_cancel₀ hd key
    linarith
  exact ⟨hne, (eq_div_iff hne).mpr (by linarith only [key])⟩

assert_no_sorry radarFactor
assert_no_sorry thirdProfile
assert_no_sorry massSign
assert_no_sorry recoverOffset

end
end V5World.Radar
