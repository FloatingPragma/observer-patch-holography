import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# The uniform offset and three normal velocities

Scalar checks on a time-symmetric vacuum slice. The curvature constraint,
normal variation equations, smooth proper survey, interchange of variation
and integration, Gauss–Bonnet and the degree integral are geometric inputs.
The equations below do not assign a normal velocity or a length to a signal.
-/

namespace ReciprocalSeam.MovingSurface.Trace

/-- In an orthonormal tangent frame II has rows (a,b), (b,d).
P is the ambient tangent sectional curvature, N is Ric(n,n).
D is the second derivative of area density divided by its initial value. -/
theorem parallel_density {a b d P N K Λ D : ℝ}
    (vacuum : 2*(P+N) = 2*Λ) (gauss : K = P+(a*d-b^2))
    (offset : D = (a+d)^2-(a^2+2*b^2+d^2)-N) :
    N = Λ-K+(a*d-b^2) ∧ D = K+(a*d-b^2)-Λ := by
  constructor
  · linear_combination vacuum/2 + gauss
  · linear_combination offset - gauss - vacuum/2

/-- A₂ is the second derivative of total area under the same unit-speed
normal offset. B integrates det II and G integrates K. -/
theorem parallel_area {A₂ B G Λ A π : ℝ}
    (density : A₂ = G+B-Λ*A) (sphere : G = 4*π) :
    A₂ = 4*π+B-Λ*A := by
  rw [density, sphere]

theorem parallel_target {A₂ B Λ A π : ℝ} (area : A₂ = 4*π+B-Λ*A)
    (zero : B = 0) : Λ*A = 12*π ↔ A₂ = -8*π := by
  constructor <;> intro h <;> linarith

/-- Take F = e₃ in an oriented orthonormal target frame. The derivatives
are u = (a,b,0), v = (c,d,0). The unit-length equation is half the
Laplacian of |F|² = 1, with z = F · ΔF. The trace reading is H = F · h.
The oriented Jacobian is ad-bc and C = |u + F × v|². -/
theorem vector_density {a b c d z K Λ H : ℝ}
    (unit : z + (a^2+b^2+c^2+d^2) = 0) (trace : H = -z-(Λ-K)) :
    H = a^2+b^2+c^2+d^2-Λ+K ∧
    Λ = K + 2*(a*d-b*c) + ((a-d)^2+(b+c)^2) - H := by
  constructor
  · linear_combination trace - unit
  · linear_combination trace - unit

/-- The opposite square also bounds the contribution of reversed orientation. -/
theorem cost (a b c d : ℝ) :
    max (-4*(a*d-b*c)) 0 ≤ (a-d)^2+(b+c)^2 := by
  apply max_le
  · linarith only [sq_nonneg (a+d), sq_nonneg (b-c)]
  · exact add_nonneg (sq_nonneg _) (sq_nonneg _)

/-- G, J, C and H denote the integrals of the corresponding scalar
densities. Degree +1 determines the signed integral, even with folds. -/
theorem vector_area {Λ A G J C H π : ℝ}
    (density : Λ*A = G+2*J+C-H) (sphere : G = 4*π) (degree : J = 4*π) :
    Λ*A = 12*π+C-H := by
  rw [density, sphere, degree]
  ring

theorem vector_target {Λ A C H π : ℝ} (area : Λ*A = 12*π+C-H) :
    Λ*A = 12*π ↔ C = H := by
  constructor <;> intro h <;> linarith

/-- If R integrates max(-J,0), the cost lower bound is 4R.
Any strictly positive excess over the trace precludes the target. -/
theorem reversed {Λ A C H R π : ℝ} (area : Λ*A = 12*π+C-H)
    (bound : 4*R ≤ C) (gap : H < 4*R) : 12*π < Λ*A := by
  linarith

/-- On the same totally geodesic sphere the two instruments must agree
even without the numerical value of Λ or the absolute area. -/
theorem consistency {A₂ Λ A π C H : ℝ}
    (offset : A₂ = 4*π+0-Λ*A) (vector : Λ*A = 12*π+C-H) :
    H = A₂+8*π+C := by
  linarith

assert_no_sorry parallel_density
assert_no_sorry parallel_area
assert_no_sorry parallel_target
assert_no_sorry vector_density
assert_no_sorry cost
assert_no_sorry vector_area
assert_no_sorry vector_target
assert_no_sorry reversed
assert_no_sorry consistency

end ReciprocalSeam.MovingSurface.Trace
