import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications for the two observers. The integral identity and the
regional entropy law are inputs here. See the derivation in moving_shell.md. -/
namespace ReciprocalSeam.MovingShell

/-- For the same rest survey W and energy E, any common offset J drops out.
The geometric derivative is supplied by the areal ruler in the proof. -/
theorem radial (η E W₁ W₂ J x₁ x₂ K μ : ℝ)
    (r₁ : η*W₁ = E*x₁-J) (r₂ : η*W₂ = E*x₂-J)
    (volume : W₂-W₁=4*μ*K) (width : K=x₂-x₁)
    (different : x₁ ≠ x₂) :
    4*η*μ=E := by
  subst K
  have eq : (4*η*μ-E)*(x₂-x₁)=0 := by
    linear_combination r₂-r₁-η*volume
  exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_right (sub_ne_zero.mpr (Ne.symm different)))

/-- The measured contrast W has a purely radial contribution C. The coefficient
of the remaining positive-weighted mean D is K. The two offsets can be arbitrary. -/
theorem finite_residual (η E K D W C W₀ C₀ Z₁ Z₂ Y₁ Y₂ : ℝ)
    (source : Y₂-Y₁ = η*W₀)
    (differences : Z₂-Z₁=Y₂-Y₁-η*W)
    (survey : W=C+K*D)
    (reference : 4*η*(W₀-C₀)=K*E) :
    K*(4*η*D-E) = 4*(Z₁-Z₂-η*(C-C₀)) := by
  linear_combination -4*η*survey + 4*differences + reference + 4*source

/-- A single weighted equality is enough on a finite band. -/
theorem mean_release (η E K D b : ℝ)
    (residual : K*(4*η*D-E)=4*b)
    (zero : b=0) (weight : K ≠ 0) (gain : η ≠ 0) :
    D=E/(4*η) := by
  rw [zero, mul_zero] at residual
  have eq := sub_eq_zero.mp ((mul_eq_zero.mp residual).resolve_left weight)
  rw [eq_div_iff (mul_ne_zero (by norm_num) gain), mul_comm]
  exact eq

/-- Once the family of means identifies the local response, the same metric
fixes both the radial and the clock terms. Here Q=1-r². -/
theorem same_clock (r Q p n' p' μ : ℝ)
    (force : r^2*(Q*n'-2*r*p)=μ)
    (shape : -r*Q*p=μ)
    (constantMass : (Q-2*r^2)*p+r*Q*p'=0)
    (radius : r ≠ 0) (inside : Q ≠ 0) :
    n'=p' := by
  have eq : r^2*Q*(n'-p') = 0 := by
    linear_combination force - shape - r*constantMass
  exact sub_eq_zero.mp ((mul_eq_zero.mp eq).resolve_left (mul_ne_zero (pow_ne_zero 2 radius) inside))

/-- Exact exclusion. The same p, with an extra 2μ/r in the clock term, gives
a different scaled release on every subhorizon tilt where μ and Q are nonzero. -/
theorem different_clock (r Q n' p μ : ℝ) (radius : r ≠ 0)
    (force : r^2*(Q*n'-2*r*p)=μ) :
    r^2*(Q*(n'-2*μ/r^2)-2*r*p)=μ*(1-2*Q) := by
  field_simp
  linear_combination force

assert_no_sorry radial
assert_no_sorry finite_residual
assert_no_sorry mean_release
assert_no_sorry same_clock
assert_no_sorry different_clock

end ReciprocalSeam.MovingShell
