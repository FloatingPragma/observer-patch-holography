import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.DirectionMixing

/-- The two opposing shifts alone cancel. An observed return that adds the
two direction amplitudes before the selector is read can have a different
opposed-winding product. -/
theorem opposed_product (a b t u : ℂ) (opposed : t * u = 1) :
    (a * t + b * u) * (a * u + b * t) =
      (a + b)^2 + a * b * (t - u)^2 := by
  calc
    _ = (a + b)^2 * (t * u) + a * b * (t - u)^2 := by ring
    _ = _ := by rw [opposed, mul_one]

/-- Clock readings pooled over two orthogonal copies of the direction sum
the same-direction products. The two cross terms vanish regardless of the
amplitudes on the clock arms. -/
theorem recorded_cross (a b c d e f : ℂ) (orth₁ : e = 0) (orth₂ : f = 0) :
    a * star c + b * star d + e * (a * star d) + f * (b * star c) =
      a * star c + b * star d := by
  simp [orth₁, orth₂]

/-- The opposite-winding pair made from the recorded-direction clock overlap
has a real nonnegative product. Positive normalization and the common standing
clock can therefore leave no parity-even phase in this comparison. -/
theorem recorded_opposed_product (a b : ℝ) (t : ℂ) :
    ((a : ℂ) * t + (b : ℂ) * star t) *
      ((a : ℂ) * star t + (b : ℂ) * t) =
        (Complex.normSq ((a : ℂ) * t + (b : ℂ) * star t) : ℂ) := by
  rw [← Complex.mul_conj]
  simp

/-- The 3:1 selector and positive quarter-turn plate give the coefficient of
the even term in the opposed-winding product normalized by the standing read. -/
theorem quarter_coefficient :
    (4 * (3 / 4 : ℂ) * (Complex.I / 4)) /
        ((3 / 4 : ℂ) + Complex.I / 4)^2 =
      (18 / 25 : ℂ) + (24 / 25 : ℂ) * Complex.I := by
  apply Complex.ext <;>
    norm_num [pow_two, Complex.div_re, Complex.div_im, Complex.normSq_apply,
      Complex.mul_re, Complex.mul_im]

/-- A return compared through an ordered native word and its adjoint reduces
to this norm sum. For odd repetitions use the forward half-word applied to
the shorter powered word. For even repetitions use just the shorter word. -/
theorem folded_read {n : ℕ} (v : Fin n → ℂ) :
    (∑ i, star (v i) * v i) = ((∑ i, Complex.normSq (v i) : ℝ) : ℂ) := by
  rw [Complex.ofReal_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_comm]
  exact Complex.mul_conj (v i)

end OPH.MamenasVisser.DirectionMixing
