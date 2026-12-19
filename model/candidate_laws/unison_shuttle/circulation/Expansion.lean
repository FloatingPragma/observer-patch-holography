import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Two-cut inference in one observer's proposed expanding chart.
Use the same calibrated norm and static correction at both cuts. The
detector limit, speed constraints, physical conversion, comoving volume
and null coupling are inputs. Distances here are comoving distances
covered in the next unit of the chosen clock. Applying an opening scale
to a whole interval needs an independent bound, e.g. monotone expansion. -/

namespace Shuttle.Circulation.Expansion

/-- For any ONE background c, the uncorrected difference yields a lower
bound on the sum of corrected norms. The action normalization is √12. -/
theorem common {X : Type*} [NormedAddCommGroup X] (x y c : X) (D : ℝ)
    (measured : D ≤ ‖x-y‖ / Real.sqrt 12) :
    D ≤ ‖x-c‖ / Real.sqrt 12 + ‖y-c‖ / Real.sqrt 12 := by
  have h := norm_sub_le (x-c) (y-c)
  rw [sub_sub_sub_cancel_right] at h
  rw [← add_div]
  exact measured.trans (div_le_div_of_nonneg_right h (Real.sqrt_nonneg _))

/-- Combine the two squared bounds. The slack includes M*(y*u-x*v)^2. -/
theorem combine (u v D M x y E : ℝ) (unit : 0 < M) (hx : 0 < x) (hy : 0 < y)
    (pos : 0 ≤ D) (contrast : D ≤ u+v)
    (first : M*u^2 ≤ x^2*E) (second : M*v^2 ≤ y^2*E) :
    M*D^2 ≤ (x+y)^2*E := by
  have left := mul_le_mul_of_nonneg_right first (by positivity : 0 ≤ y*(x+y))
  have right := mul_le_mul_of_nonneg_right second (by positivity : 0 ≤ x*(x+y))
  have gap := mul_nonneg unit.le (sq_nonneg (y*u-x*v))
  apply le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ pos contrast 2) unit.le)
  apply (mul_le_mul_iff_right₀ (mul_pos hx hy)).mp
  linarith only [left, right, gap]

/-- E bounds both proper energies. The common positive factor μ converts
the normalized squared flux to a comoving field cost. -/
theorem energy (a b p q μ u v E D : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hp : 0 < p) (hq : 0 < q)
    (moveA : a*p ≤ 1) (moveB : b*q ≤ 1) (unit : 0 < μ) (budget : 0 ≤ E)
    (pos : 0 ≤ D) (contrast : D ≤ u+v)
    (first : μ*u^2 ≤ a*E) (second : μ*v^2 ≤ b*E) :
    μ*D^2 / (Real.sqrt (1/p) + Real.sqrt (1/q))^2 ≤ E := by
  have cap {r s : ℝ} (hr : 0 < r) (hs : 0 < s) (h : r*s ≤ 1) :
      r*E ≤ (Real.sqrt (1/s))^2*E := by
    rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 1/s)]
    exact mul_le_mul_of_nonneg_right ((le_div_iff₀ hs).mpr h) budget
  apply (div_le_iff₀' (by positivity : 0 < (Real.sqrt (1/p) + Real.sqrt (1/q))^2)).mpr
  exact combine u v D μ _ _ E unit (by positivity) (by positivity) pos contrast
    (first.trans (cap ha hp moveA)) (second.trans (cap hb hq moveB))

/-- δ is a common upper bound on -dH/dτ at the cuts in the homogeneous
spatially flat interpretation. V is a common comoving volume. -/
theorem nullBound (a b p q κ μ V u v δ D : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hp : 0 < p) (hq : 0 < q)
    (moveA : a*p ≤ 1) (moveB : b*q ≤ 1) (unit : 0 < μ) (coupling : 0 < κ)
    (volume : 0 < V) (upper : 0 ≤ δ) (pos : 0 ≤ D) (contrast : D ≤ u+v)
    (first : κ*μ*u^2 ≤ (3/2)*V*a^4*δ) (second : κ*μ*v^2 ≤ (3/2)*V*b^4*δ) :
    2*κ*μ*D^2 / (3*V*(1/p^2 + 1/q^2)^2) ≤ δ := by
  have cap {r s : ℝ} (hr : 0 < r) (hs : 0 < s) (h : r*s ≤ 1) :
      (3/2)*V*r^4*δ ≤ (1/s^2)^2*((3/2)*V*δ) := by
    have h4 : r^4 ≤ (1/s^2)^2 := by
      have h2 := pow_le_pow_left₀ hr.le ((le_div_iff₀ hs).mpr h) 2
      rw [div_pow, one_pow] at h2
      rw [show (4 : ℕ) = 2*2 from rfl, pow_mul]
      exact pow_le_pow_left₀ (sq_nonneg _) h2 2
    have bound := mul_le_mul_of_nonneg_right h4 (by positivity : 0 ≤ (3/2)*V*δ)
    linarith only [bound]
  have h := combine u v D (κ*μ) (1/p^2) (1/q^2) ((3/2)*V*δ)
    (by positivity) (by positivity) (by positivity) pos contrast
    (first.trans (cap ha hp moveA)) (second.trans (cap hb hq moveB))
  apply (div_le_iff₀ (by positivity : 0 < 3*V*(1/p^2 + 1/q^2)^2)).mpr
  linarith only [h]

assert_no_sorry common
assert_no_sorry combine
assert_no_sorry energy
assert_no_sorry nullBound
#print axioms common
#print axioms energy
#print axioms nullBound

end Shuttle.Circulation.Expansion
