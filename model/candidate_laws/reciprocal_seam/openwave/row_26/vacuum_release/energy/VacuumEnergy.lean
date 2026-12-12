import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.VacuumEnergy
set_option autoImplicit false

/-- The unit-step stationary oscillator, in area-normalized coordinates.
The oscillator coordinate has variance X and centered momentum has variance
P, both divided by the action. Its raw momentum includes a shear hλ/2.
Stationarity and the pure covariance product give the local energy identity. -/
theorem raw_meter (h w ω X P : ℝ)
    (freq : ω^2 = w*(1-h^2*w/4))
    (hx : 2*ω*X = 1) (pure : 4*X*P = 1) :
    P + (h*w/2)^2*X - h^2/4 * (w^2*X) = ω/2 ∧
      (w*X + P + (h*w/2)^2*X - h^2/2 * (w^2*X))/2 = ω/2 := by
  have hp : P = ω/2 := by
    nlinarith only [congrArg (fun z => z*P) hx, congrArg (fun z => z*ω) pure]
  have hk : w*(1-h^2*w/4)*X = ω/2 := by
    rw [← freq]
    nlinarith only [congrArg (fun z => z*ω) hx]
  constructor <;> linarith only [hp, hk]

/-- Equal area subtraction removes any additive area cost. An offset b
per mode survives since a Dirichlet disc has m*n + 1 modes. -/
theorem counterterm (p n area a b ep e6 : ℝ) :
    (ep + a*p*area + b*(p*n+1)) -
    p/6*(e6 + a*6*area + b*(6*n+1)) =
    ep-p/6*e6 + b*(1-p/6) := by ring

/-- Ratio comparison needs no fitted coupling and no division by an
observed acceleration. -/
theorem transfer (m4 m5 a4 a5 : ℝ) (hm : m4 < 2*m5) (ha : 2*a5 < a4) :
    ¬ ∃ G : ℝ, 0 < G ∧ a4 = G*m4 ∧ a5 = G*m5 := by
  rintro ⟨G, hg, rfl, rfl⟩
  linarith only [mul_lt_mul_of_pos_left hm hg,ha]

assert_no_sorry raw_meter
assert_no_sorry counterterm
assert_no_sorry transfer
end OPH.VacuumEnergy
