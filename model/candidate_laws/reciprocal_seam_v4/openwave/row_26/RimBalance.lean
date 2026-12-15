import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite reduction for a unit de Sitter static cap. P denotes π, r = q(a)/a
and L is the change in curvature coupling from ξ = 1/6. V and B integrate
the same subtracted field-square contrast over the cap and its rim.
The Green identity, source identification, metric response and edge
prescription are inputs. No physical stationarity is assumed by the algebra. -/

namespace ReciprocalSeam.RimBalance

/-- W integrates f U, Q integrates q(x) U/a and D integrates f ΔU.
The outward normal derivative of f is −1 in the supplied Green identity. -/
theorem normal_shift {r V B W Q D H : ℝ}
    (weight : Q = W + r*V) (green : D = -3*Q + B)
    (normal : H = -3*W - D) :
    H = 3*r*V - B := by
  rw [normal, green, weight]
  ring

/-- Y is the regional entropy slope, A the area slope at fixed proper
volume, T the conformal stress integral and E the assumed Wald edge slope.
The metric equation is an independent hypothesis on the same region. -/
theorem total_slope {P L r V B W Q D H T Y η A E : ℝ}
    (weight : Q = W + r*V) (green : D = -3*Q + B)
    (normal : H = -3*W - D)
    (regional : Y = 2*P*(T + (1/6)*B))
    (metric : η*A = -2*P*(T + L*H))
    (edge : E = -2*P*(1/6 + L)*B) :
    Y + η*A + E = -6*P*L*r*V := by
  rw [regional, metric, edge, normal_shift weight green normal]
  ring

/-- At zero integrated contrast the stationary test is blind to L. -/
theorem stationary_iff {P L r V S : ℝ}
    (hP : 0 < P) (hr : 0 < r) (slope : S = -6*P*L*r*V) :
    S = 0 ↔ L = 0 ∨ V = 0 := by
  have eq : S = -(6*P*r)*(L*V) := by rw [slope]; ring
  have gain : 0 < 6*P*r := mul_pos (mul_pos (by linarith) hP) hr
  rw [eq, mul_eq_zero, or_iff_right (neg_ne_zero.mpr gain.ne'), mul_eq_zero]

theorem selects_conformal {P L r V S : ℝ}
    (hP : 0 < P) (hr : 0 < r) (hv : 0 < V)
    (slope : S = -6*P*L*r*V) :
    S = 0 ↔ L = 0 := by
  rw [stationary_iff hP hr slope, or_iff_left hv.ne']

/-- A one-sided maximum on a positive dial gives only a sign constraint. -/
theorem ceiling_iff {P L r V S : ℝ}
    (hP : 0 < P) (hr : 0 < r) (hv : 0 < V)
    (slope : S = -6*P*L*r*V) :
    S ≤ 0 ↔ 0 ≤ L := by
  have eq : S = -(6*P*r*V*L) := by rw [slope]; ring
  have gain : 0 < 6*P*r*V := mul_pos (mul_pos (mul_pos (by linarith) hP) hr) hv
  rw [eq, neg_nonpos, mul_nonneg_iff_of_pos_left gain]

/-- Include all errors in the residual ε before bounding the coupling. -/
theorem resolution {P L r V S ε : ℝ}
    (hP : 0 < P) (hr : 0 < r) (hv : 0 < V)
    (slope : S = -6*P*L*r*V) (error : |S| ≤ ε) :
    |L| ≤ ε / (6*P*r*V) := by
  have eq : S = -(L*(6*P*r*V)) := by rw [slope]; ring
  have gain : 0 < 6*P*r*V := mul_pos (mul_pos (mul_pos (by linarith) hP) hr) hv
  rw [eq, abs_neg, abs_mul, abs_of_pos gain] at error
  exact (le_div_iff₀ gain).mpr error

assert_no_sorry normal_shift
assert_no_sorry total_slope
assert_no_sorry stationary_iff
assert_no_sorry selects_conformal
assert_no_sorry ceiling_iff
assert_no_sorry resolution

end ReciprocalSeam.RimBalance
