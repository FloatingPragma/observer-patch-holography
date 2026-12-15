import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The local propagation calculation supplies a Hermitian response on two
active launch amplitudes, in units of 1/256 per unit change of p. These
lemmas check its sign and the four independent real comparisons.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ColourTransfer.lean -/

namespace ReciprocalSeam.ColourTransfer

noncomputable section

open Complex

def response (a b c d : ℝ) (u v : ℂ) : ℝ :=
  a * normSq u + b * normSq v + 2 * (((c : ℂ) - I * d) * star u * v).re

def transfer := response 13 20 7 1

/-- Divide a two-arm score by two to normalize the equally weighted launch.
The +i preparation puts its phase on v. -/
theorem phaseReadings (a b c d : ℝ) :
    response a b c d 1 0 = a ∧ response a b c d 0 1 = b ∧
    response a b c d 1 1 / 2 - response a b c d 1 (-1) / 2 = 2 * c ∧
    response a b c d 1 I / 2 - response a b c d 1 (-I) / 2 = 2 * d := by
  simp [response, mul_re, mul_im]
  constructor <;> ring

/-- Within the Hermitian model, two sharp readings and two differences
identify the response on every coherent launch, including its imaginary sign. -/
theorem identify {a b c d : ℝ}
    (hu : response a b c d 1 0 = 13) (hv : response a b c d 0 1 = 20)
    (hr : response a b c d 1 1 / 2 - response a b c d 1 (-1) / 2 = 14)
    (hi : response a b c d 1 I / 2 - response a b c d 1 (-I) / 2 = 2) :
    response a b c d = transfer := by
  obtain ⟨ha,hb,hc,hd⟩ := phaseReadings a b c d
  have h1 : a = 13 := ha.symm.trans hu
  have h2 : b = 20 := hb.symm.trans hv
  have h3 : c = 7 := by linarith
  have h4 : d = 1 := by linarith
  rw [h1, h2, h3, h4]
  rfl

theorem squares (u v : ℂ) :
    5 * (transfer u v - 8 * (normSq u + normSq v)) =
      (5 * u.re + 7 * v.re + v.im)^2 +
      (5 * u.im + 7 * v.im - v.re)^2 + 10 * normSq v := by
  simp [transfer, response, normSq_apply, mul_re, mul_im]
  ring

theorem lower (u v : ℂ) :
    (normSq u + normSq v) / 32 ≤ transfer u v / 256 := by
  linarith [squares u v, sq_nonneg (5 * u.re + 7 * v.re + v.im),
    sq_nonneg (5 * u.im + 7 * v.im - v.re), normSq_nonneg v]

theorem positive {u v : ℂ} (h : 0 < normSq u + normSq v) :
    0 < transfer u v / 256 := by
  linarith [lower u v]

assert_no_sorry identify
assert_no_sorry positive

end
end ReciprocalSeam.ColourTransfer
