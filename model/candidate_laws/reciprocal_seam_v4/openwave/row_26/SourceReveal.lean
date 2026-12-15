import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.Convert
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! One outcome of a balanced, affine two-arm experiment. The rates and
their directional derivatives are inputs. All three rates are positive.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SourceReveal.lean -/

namespace ReciprocalSeam.SourceReveal

/-- Disclosing the label gives the squared gradient of the conditional
arm angle, weighted by the pooled probability and divided by the step squared. -/
theorem reveal {p b u v h : ℝ} (hp : 0 < p) (hh : h ≠ 0)
    (hpos : 0 < p + h * b) (hneg : 0 < p - h * b) :
    (((u + h*v)^2 / (p + h*b) + (u - h*v)^2 / (p - h*b))/2 - u^2/p) / h^2 =
      p * ((p*v - b*u)/p^2)^2 / (1 - h^2*(b/p)^2) := by
  have den : 1 - h^2 * (b/p)^2 = ((p+h*b)*(p-h*b))/p^2 := by
    field_simp
    ring
  rw [den]
  field_simp
  ring

/-- Loss in the ordinary Fisher metric when two outcomes are merged. -/
theorem merge {p q u v : ℝ} (hp : 0 < p) (hq : 0 < q) :
    u^2/p + v^2/q - (u+v)^2/(p+q) =
      p*q/(p+q) * (u/p-v/q)^2 := by
  field_simp
  ring

/-- A merge of two outcomes with zero source derivatives loses the same
ordinary information whether the source label is visible or hidden. -/
theorem blind {p q u v h : ℝ} (hp : 0 < p) (hq : 0 < q) (hh : h ≠ 0) :
    (((u + h*0)^2 / p + (v + h*0)^2 / q +
      (u - h*0)^2 / p + (v - h*0)^2 / q) / 2 - (u+v)^2/(p+q) -
      p*q/(p+q) * (u/p - v/q)^2) / h^2 = 0 := by
  rw [← merge hp hq]
  field_simp
  ring

/-- For positive step h and fixed directional derivative w of the local
score z. The affine disclosed probabilities supply this scalar factor. -/
theorem revealDerivative {a p z w h : ℝ} (_hh : 0 < h) (hz : 1 - (h*z)^2 ≠ 0) :
    HasDerivAt (fun t : ℝ => p*w^2 * ((1 - (a*t/h)^2) /
      ((1 + t*z) * ((1 + (1-a)*t*z)^2 - (h*z)^2))))
      (p*w^2 * z * ((2*a-3) + h^2*z^2) / (1 - h^2*z^2)^2) 0 := by
  have x := hasDerivAt_id' (0 : ℝ)
  have n := HasDerivAt.const_sub 1 (((x.const_mul a).div_const h).pow 2)
  have l := HasDerivAt.const_add 1 (x.mul_const z)
  have r := HasDerivAt.const_add 1 ((x.const_mul (1-a)).mul_const z)
  have d := l.mul (HasDerivAt.sub_const ((h*z)^2) (r.pow 2))
  have hn := n.fun_div d (by simpa using hz)
  convert hn.const_mul (p*w^2) using 1
  simp [mul_pow]
  ring

/-- Continuous extension of the derivative in h. The cross-multiplied
identity also covers a vanishing baseline slope. -/
theorem revealLimit (a p z w : ℝ) :
    p*w^2*z*((2*a-3) + 0^2*z^2)/(1 - 0^2*z^2)^2 =
      (1-2*a/3) * (p*w^2*z*((2*0-3) + 0^2*z^2)/(1 - 0^2*z^2)^2) := by
  ring

end ReciprocalSeam.SourceReveal
