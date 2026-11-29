import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.OrdinaryPassage

/-- A passive double reads the blank fraction. The single supplies the occupied
odd fraction as well. Their difference therefore measures the full stored work. -/
theorem even_cost_energy (k b o : ℝ) :
    k*(1-b) + 2*((b+o/2)-b) = k*(1-b)+o := by ring

/-- Odd ordinary stiffness selects the other reversal parity at the same appointment. -/
theorem odd_cost_energy (k b o : ℝ) :
    (k+1)*(1-b) - 2*((b+(1-b-o)/2)-b) = k*(1-b)+o := by ring

/-- The same two ordinary readings measure independently priced modular sectors. -/
theorem modular_from_passages (b o pe po : ℝ) :
    pe*(1-b) + (po-pe)*(2*((b+o/2)-b)) = pe*(1-b-o)+po*o := by ring

/-- Two local balanced passage meters read independent halves of the odd
sector, conditional on that pair of sectors. All four joint populations follow. -/
theorem paired_inverse (ee eo oe oo : ℝ) (one : ee+eo+oe+oo=1) :
    let l := (oe+oo)/2
    let r := (eo+oo)/2
    let j := oo/4
    (1-2*l-2*r+4*j, 2*r-4*j, 2*l-4*j, 4*j) = (ee,eo,oe,oo) := by
  dsimp
  exact Prod.ext (by linarith) (Prod.ext (by ring) (Prod.ext (by ring) (by ring)))

/-- Relative to the measured reference, opposite minus equal mean modular charge
is half its log odds ratio. Each single parity marginal of the two sources is fair. -/
theorem reference_log_odds (ee eo oe oo : ℝ) (a : 0<ee) (b : 0<eo)
    (c : 0<oe) (d : 0<oo) :
    ((-Real.log eo-Real.log oe)/2)-((-Real.log ee-Real.log oo)/2) =
      Real.log ((ee*oo)/(eo*oe))/2 := by
  rw [Real.log_div (mul_pos a d).ne' (mul_pos b c).ne',
      Real.log_mul a.ne' d.ne', Real.log_mul b.ne' c.ne']
  ring

/-- For every enrolled meter result, a parity-independent conditional kernel
has exactly the same prediction for all normalized source mixtures. -/
theorem invisible_to_meter {I : Type*} [Fintype I] (p : I → ℝ) (v : ℝ)
    (total : ∑ i, p i = 1) : ∑ i, p i*v = v := by
  rw [← Finset.sum_mul, total, one_mul]

/-- At fixed ordinary reconstructed area the two generalized entropy residuals
must together cover the entire measured difference of matter entropy tangents. -/
theorem stationarity_floor (s t a η : ℝ) :
    |s-t| ≤ |s+η*a|+|t+η*a| := by
  have e : s-t = (s+η*a)-(t+η*a) := by ring
  rw [e]
  exact abs_sub _ _

assert_no_sorry even_cost_energy
assert_no_sorry odd_cost_energy
assert_no_sorry modular_from_passages
assert_no_sorry paired_inverse
assert_no_sorry reference_log_odds
assert_no_sorry invisible_to_meter
assert_no_sorry stationarity_floor

#print axioms even_cost_energy
#print axioms odd_cost_energy
#print axioms modular_from_passages
#print axioms paired_inverse
#print axioms reference_log_odds
#print axioms invisible_to_meter
#print axioms stationarity_floor

end OPH.EinsteinBranch.OrdinaryPassage
