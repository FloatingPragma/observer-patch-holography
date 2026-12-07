import ObserverPatchHolography.EinsteinBranch.StaticMassFlux
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog

/-! Differential weighing of a supported static source. Each arm is compared
with its own blank, in a common rest frame and energy unit. -/
namespace OPH.EinsteinBranch.SourceWeighing

/-- On the calibrated weak-field branch the clock-flux source differs from
reported material work by four terms, all in ordinary source-energy units.
The source can have internal pressure. -/
theorem source_budget (mass work uncovered pressure rim bulk residual flux κ : ℝ)
    (hk : κ ≠ 0) (clock : flux = κ * mass / 2)
    (virial : pressure = rim - bulk)
    (poisson : flux = κ * ((work + uncovered) + pressure) / 2 + κ * residual / 2) :
    mass - work = uncovered + rim - bulk + residual := by
  have h := StaticMassFlux.mass_flux flux (work + uncovered) pressure rim bulk
    (κ * residual / 2) κ virial poisson
  rw [clock] at h
  have key : κ * (mass - work - (uncovered + rim - bulk + residual)) = 0 := by
    linear_combination 2*h
  exact sub_eq_zero.mp ((mul_eq_zero.mp key).resolve_left hk)

/-- Signed interval certificates for all corrections suffice to infer the
sign of the gravitating excess from a material work comparison. -/
theorem source_error (mass work store rim bulk field es er eb ef : ℝ)
    (budget : mass - work = store + rim - bulk + field)
    (hs : |store| ≤ es) (hr : |rim| ≤ er) (hb : |bulk| ≤ eb) (hf : |field| ≤ ef) :
    |mass - work| ≤ es + er + eb + ef := by
  rw [budget, abs_le]
  rcases abs_le.mp hs with ⟨s₁,s₂⟩
  rcases abs_le.mp hr with ⟨r₁,r₂⟩
  rcases abs_le.mp hb with ⟨b₁,b₂⟩
  rcases abs_le.mp hf with ⟨f₁,f₂⟩
  constructor <;> linarith

/-- Every normalized zero-mean-work mixture of the three measured reservoir
arms transfers the same amount between the two material readings. -/
theorem zero_work_sectors (p q r : ℝ) (norm : p + q + r = 1)
    (work : (33/2)*p + 8*q - r/2 = 0) :
    16*p + 8*q = 8/17 ∧ (p-r)/2 = -(8/17) := by
  constructor <;> linarith

/-- Vary an interior tag distribution by (+t,-2t,+t). Both sector energies
are constant along this line. The entropy of the initially observed location
can vary at first order. -/
theorem location_entropy_slope {p q r : ℝ} (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    HasDerivAt (fun t : ℝ =>
      Real.negMulLog (p + t) + Real.negMulLog (q - 2*t) + Real.negMulLog (r+t))
      (Real.log (q^2/(p*r))) 0 := by
  have first : HasDerivAt (fun t : ℝ => p + t) 1 0 := by
    simpa using (hasDerivAt_const (0 : ℝ) p).add (hasDerivAt_id (0 : ℝ))
  have second : HasDerivAt (fun t : ℝ => q - 2*t) (-2) 0 := by
    convert (hasDerivAt_const (0:ℝ) q).sub ((hasDerivAt_id (0:ℝ)).const_mul 2) using 1
    simp
  have third : HasDerivAt (fun t : ℝ => r + t) 1 0 := by
    simpa using (hasDerivAt_const (0 : ℝ) r).add (hasDerivAt_id (0 : ℝ))
  have h₁ := (Real.hasDerivAt_negMulLog (by simpa using hp.ne' : p+0 ≠ 0)).comp 0 first
  have h₂ := (Real.hasDerivAt_negMulLog (by simpa using hq.ne' : q-2*0 ≠ 0)).comp 0 second
  have h₃ := (Real.hasDerivAt_negMulLog (by simpa using hr.ne' : r+0 ≠ 0)).comp 0 third
  rw [Real.log_div (pow_pos hq _).ne' (mul_pos hp hr).ne', Real.log_pow, Real.log_mul hp.ne' hr.ne']
  convert (h₁.add h₂).add h₃ using 1
  simp
  ring

/-- With two constant sector gains and independently bounded additive error,
the zero-work source directly tests their difference. -/
theorem sector_gain_bound (a b observed error ε : ℝ)
    (read : observed = (8/17)*a - (8/17)*b + error) (he : |error| ≤ ε) :
    |a-b| ≤ (17/8) * (|observed| + ε) := by
  rcases abs_le.mp he with ⟨lo,hi⟩
  have lower := neg_abs_le observed
  have upper := le_abs_self observed
  apply abs_le.mpr
  constructor <;> linarith

/-- On a linear two-sector source, with linearity established separately, an ordinary
pure-load reference and the balanced null determine the response everywhere
on that span. The ordinary strength is independently given. -/
theorem ordinary_and_null_suffice (a b ordinary : ℝ)
    (reference : 8*a = 8*ordinary) (balanced : (8/17)*a - (8/17)*b = 0)
    (load exchange : ℝ) :
    a*load + b*exchange = ordinary*(load + exchange) := by
  have ha : a = ordinary := by linarith
  have hb : b = ordinary := by linarith
  rw [ha,hb]
  ring

/-- The negative arm is pure exchange. The zero endpoint is admitted when
the independently bounded total correction reaches half an energy unit. -/
theorem negative_arm (mass ε : ℝ) (precision : ε < 1/2)
    (reading : |mass - (-1/2)| ≤ ε) : mass < 0 := by
  have h := (abs_le.mp reading).2
  linarith

assert_no_sorry source_budget
assert_no_sorry source_error
assert_no_sorry zero_work_sectors
assert_no_sorry location_entropy_slope
assert_no_sorry sector_gain_bound
assert_no_sorry ordinary_and_null_suffice
assert_no_sorry negative_arm

end OPH.EinsteinBranch.SourceWeighing
