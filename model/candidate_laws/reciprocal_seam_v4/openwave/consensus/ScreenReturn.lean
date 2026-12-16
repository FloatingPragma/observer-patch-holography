import Mathlib.Analysis.Complex.Norm
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four terminal hit probabilities recover a complex guide amplitude.
The reference phase, return routing and local contact amplitudes are
inputs. No assumption on the length of the intervening guide is used. -/

namespace ReciprocalSeam.ScreenReturn

noncomputable section

open Complex

def a : ℂ := (1 - I) / 2
def b : ℂ := (1 + I) / 2

def read (z w y m : ℝ) : ℂ :=
  ⟨2*y - w - z, w + 2*y - 4*m⟩

/-- The reference site contains b and the returned site contains aU.
Other guide exits count among non-hits, without conditioning on return. -/
theorem recover (U : ℂ) :
    read (normSq b) (normSq (a * U))
      (normSq (a * b + b * (a * U))) (normSq (a^2 * b + b * (a * U))) = U := by
  apply Complex.ext <;>
    simp [read, a, b, Complex.normSq_apply, Complex.mul_re, Complex.mul_im,
      pow_two] <;> ring

/-- The largest possible squared error on the four-rate box is 53 ε². -/
theorem squared_error (z w y m ε : ℝ) (hz : |z| ≤ ε) (hw : |w| ≤ ε)
    (hy : |y| ≤ ε) (hm : |m| ≤ ε) :
    ‖read z w y m‖^2 ≤ 53 * ε^2 := by
  have he := (abs_nonneg _).trans hz
  rw [abs_le] at hz hw hy hm
  let x := 2*y - w - z
  let t := w + 2*y - 4*m
  have hx : |x| ≤ 4*ε := by unfold x; rw [abs_le]; constructor <;> linarith
  have ht : |t| ≤ 7*ε := by unfold t; rw [abs_le]; constructor <;> linarith
  have sum : |x| + |t| ≤ 9*ε := by
    rcases le_total 0 x with h|h <;> rcases le_total 0 t with k|k <;>
      simp only [abs_of_nonneg, abs_of_nonpos, h, k] <;> unfold x t <;> linarith
  have p := mul_nonneg (sub_nonneg.mpr ht)
    (show 0 ≤ 5*ε + |t| - |x| by linarith [abs_nonneg t])
  have q := mul_nonneg (sub_nonneg.mpr sum)
    (show 0 ≤ 2*ε + |x| by linarith [abs_nonneg x])
  rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
  change x*x + t*t ≤ _
  nlinarith only [p, q, sq_abs x, sq_abs t]

/-- Any two raw probability tables within ε per entry give amplitudes
within 8 ε in complex norm. -/
theorem stability (z w y m Z W Y M ε : ℝ)
    (hz : |z - Z| ≤ ε) (hw : |w - W| ≤ ε)
    (hy : |y - Y| ≤ ε) (hm : |m - M| ≤ ε) :
    ‖read z w y m - read Z W Y M‖ ≤ 8 * ε := by
  have linear : read z w y m - read Z W Y M = read (z-Z) (w-W) (y-Y) (m-M) := by
    apply Complex.ext <;> simp [read] <;> ring
  rw [linear]
  have he := (abs_nonneg _).trans hz
  nlinarith [squared_error _ _ _ _ ε hz hw hy hm]

assert_no_sorry recover
assert_no_sorry squared_error
assert_no_sorry stability

end
end ReciprocalSeam.ScreenReturn
