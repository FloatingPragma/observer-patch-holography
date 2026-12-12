import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

set_option autoImplicit false

namespace ReciprocalSeam.ContrastFloor

/-- M is the accepted mass, U the squared uniform component,
V the orthogonal mass.  The two eigenvalue bounds hold on every
placement. Failed inventory checks are counted with zero signal. -/
theorem concentration (M U V S D : ℝ)
    (hM : M ≤ 1) (h : U + V = M)
    (witness : S ≤ 8 * U + 5 * V) (measured : 8 - D ≤ S) :
    V ≤ D / 3 ∧ 1 - D / 3 ≤ U := by
  constructor <;> linarith

/-- A and B are the work-weighted norms of the two components,
C is the total root price. F is the uniform disconnected floor.
L and R enclose the roots from below and above respectively. -/
theorem separation (M U V S D F A B C W L R : ℝ)
    (hM : M ≤ 1) (h : U + V = M)
    (witness : S ≤ 8 * U + 5 * V) (measured : 8 - D ≤ S)
    (hf : 0 ≤ F) (ha : F * U ≤ A*A) (hb : B*B ≤ 12 * V)
    (hA : 0 ≤ A) (tri : A ≤ C + B) (work : C*C ≤ W)
    (lower : L*L ≤ F*(1 - D / 3)) (upper : 12*(D/3) ≤ R*R)
    (hr : 0 ≤ R) (pos : R ≤ L) :
    (L-R)*(L-R) ≤ W := by
  obtain ⟨hv, hu⟩ := concentration M U V S D hM h witness measured
  have hl : L ≤ A := by
    have h1 := mul_le_mul_of_nonneg_left hu hf
    nlinarith
  have h2 : B ≤ R := by nlinarith
  have h3 : L-R ≤ C := by linarith
  have h4 : 0 ≤ C := by linarith
  nlinarith

/-- A common instrument and any two residual responses x and y.
A rotation preserves their distance. The squared discrepancy from
the unrotated difference is bounded by four times its squared norm. -/
theorem rotation_bound (sx sy xy : ℝ)
    (eq : sx = sy) (cs : 0 ≤ sx + sy + 2 * xy) :
    sx + sy - 2 * xy ≤ 4 * sx := by linarith

end ReciprocalSeam.ContrastFloor
