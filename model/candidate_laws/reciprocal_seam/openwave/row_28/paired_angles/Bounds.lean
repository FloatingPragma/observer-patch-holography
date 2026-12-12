import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ObliqueRay

/-- g is the inner value, H is the integrated excess, I is the
integrated gain and G the full-interval mean. Analytic inputs are
the integral estimate and the mean ordering in README. -/
theorem comparison {x g H G I v : ℝ} (hx : 0 < x) (hu : x < 1)
    (hI : I = (1-x)*g + H) (hi : 0 ≤ I) (mean : I ≤ (1-x)*G)
    (bound : v ≤ (1-x^2)*g^2 + 2*(1+x)*g*H + H^2) :
    v ≤ 2*G*I - I^2 ∧ (v = 2*G*I - I^2 → H = 0) := by
  have e : (1-x)*(2*G*I-I^2 - ((1-x^2)*g^2 + 2*(1+x)*g*H + H^2)) =
      2*I*((1-x)*G-I) + 2*x*H^2 := by rw [hI]; ring
  have lo := mul_nonneg (show 0 ≤ 2*I by linarith) (sub_nonneg.mpr mean)
  have he : 0 ≤ 2*x*H^2 := mul_nonneg (by linarith) (sq_nonneg H)
  have hv := mul_le_mul_of_nonneg_left bound (show 0 ≤ 1-x by linarith)
  constructor
  · by_contra! bad
    have := mul_lt_mul_of_pos_left bad (show 0 < 1-x by linarith)
    linarith only [lo, he, hv, this, e]
  · intro eq
    by_contra ne
    have strict := mul_pos (show 0 < 2*x by linarith) (sq_pos_of_ne_zero ne)
    rw [eq] at hv
    linarith only [lo, strict, hv, e]

/-- The two opposite bounds from the opening and endpoint. -/
theorem pin {Q E w trial : ℝ} (he : 0 < E) (opening : trial ≤ Q)
    (exit : Q*E ≤ w) (matchExit : trial*E = w) :
    Q = trial ∧ Q*E = w := by
  have eq : Q = trial := by nlinarith
  exact ⟨eq, eq.symm ▸ matchExit⟩

assert_no_sorry comparison
assert_no_sorry pin
end ObliqueRay
