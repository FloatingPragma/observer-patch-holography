import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! First variations on a stationary spherical shell in unit horizon coordinates.
n = δ log N, p = δ log √F. The two moments are integrals of x n and x p
against dx, respectively. The hypotheses retain the clock and marker
calibrations, and the integrated geodesic identity after integration by parts.
This file proves the finite algebra. No vacuum equation is assumed. -/
namespace ReciprocalSeam.ReleaseCount

/-- C is the marker count weighted by u/x. The rate uses the proper gate
duration at u. The result is the integrated inward change, −∫ δa dx. -/
theorem integrated (u v nu nv mn mp z k inward : ℝ)
    (clock : z = nv - nu)
    (rate : (v^2-u^2)*(k+nu) = 2*(mn-mp))
    (release : inward = (1-v^2)*nv - (1-u^2)*nu + 2*mn - 2*mp) :
    (1-v^2)*z + (v^2-u^2)*k = inward := by
  linear_combination (1-v^2)*clock + rate - release

/-- A common additive lapse shift cancels. A fractional density drift d
survives in the count rate and can imitate an inward change. -/
theorem calibration (u v nu nv mn mp c d z k : ℝ)
    (clock : z = nv - nu)
    (rate : (v^2-u^2)*(k+nu) = 2*(mn-mp)) :
    z = (nv+c) - (nu+c) ∧
    (v^2-u^2)*(k+d+(nu+c)) =
      2*(mn+c*(v^2-u^2)/2-mp) + (v^2-u^2)*d := by
  constructor
  · linear_combination clock
  · linear_combination rate

/-- In a band, a change −μ/x² predicts a mean inward change μ/(u v).
The converse identifies a band mean only. -/
theorem band (u v μ inward : ℝ) (hu : 0 < u) (h : u < v) :
    inward = μ*(1/u - 1/v) ↔ inward/(v-u) = μ/(u*v) := by
  have hv : 0 < v := lt_trans hu h
  have hd : 0 < v-u := sub_pos.mpr h
  rw [div_eq_iff hd.ne']
  have eq : μ*(1/u - 1/v) = μ/(u*v)*(v-u) := by
    field_simp
  rw [eq]

/-- Direct comparison with an independently calibrated source and area
coefficient. Equality tests a predicted strength without fitting it. -/
theorem strength (u v η E μ z k inward : ℝ)
    (hu : 0 < u) (h : u < v) (hη : 0 < η)
    (readout : (1-v^2)*z + (v^2-u^2)*k = inward)
    (source : μ = E/(4*η)) :
    inward = μ*(1/u - 1/v) ↔
      4*η*u*v*((1-v^2)*z + (v^2-u^2)*k)/(v-u) = E := by
  have hv : 0 < v := lt_trans hu h
  have hd : 0 < v-u := sub_pos.mpr h
  rw [readout, band u v μ inward hu h, source]
  field_simp

/-- The more restrictive common-profile forecast used in the numerical
panel. The first two hypotheses are separate endpoint predictions. -/
theorem common_profile (u v μ nu nv z k : ℝ)
    (inner : u*(1-u^2)*nu = -μ) (outer : v*(1-v^2)*nv = -μ)
    (clock : z = nv-nu) (rate : k = -nu) :
    u*v*((1-v^2)*z + (v^2-u^2)*k) = μ*(v-u) := by
  linear_combination u*outer - v*inner + u*v*(1-v^2)*clock + u*v*(v^2-u^2)*rate

assert_no_sorry integrated
assert_no_sorry calibration
assert_no_sorry band
assert_no_sorry strength
assert_no_sorry common_profile

end ReciprocalSeam.ReleaseCount
