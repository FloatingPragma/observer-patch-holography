import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Implications for a common static optical and spatial interpretation.
The survey scores and calibration hypotheses are inputs. -/
namespace ReciprocalSeam.StandingCuts
set_option autoImplicit false

/-- Once the blank flux is conditioned upon, its moving label must still
be counted. Here X is its motion and Y another correlated flux reading. -/
theorem conditional (X Y k v c : ℝ) (cal : k*v=c) :
    v^2*(Y-k*X)^2 = (v*Y-c*X)^2 := by
  rw [← cal]
  ring

/-- For one stationary interior edge, the two oriented contributions
to the signed first moment give its full midpoint virial. -/
theorem interior (x y p : ℝ) :
    ((y-x)*p+(x-y)*(-p))/2 = -(x*p+y*(-p)) := by ring

/-- At a crossing, subtract the interior endpoint moment. -/
theorem crossing (x y p : ℝ) :
    ((x+y)/2)*p - x*p = (y-x)*p/2 := by ring

/-- An inward coefficient cannot be constant on both radial bands
when the optical average falls and the spatial mass rises. -/
theorem falling (Y Z O P M N : ℝ)
    (a : Y=2*O-M) (b : Z=2*P-N) (space : M<N) (light : P≤O) : Z<Y := by
  linarith

/-- q and p are spatial and rim readings divided by the optical
coefficient. A common relative-error budget constrains their growth. -/
theorem mismatch (q₁ q₂ p₁ p₂ k β e : ℝ) (pos : 0 ≤ β)
    (first : k ≤ (1+e)*(q₁+β*p₁)) (second : (1-e)*(q₂+β*p₂) ≤ k)
    (rim : e*(p₂+p₁) ≤ p₂-p₁) : q₂-q₁ ≤ e*(q₂+q₁) := by
  linarith [mul_le_mul_of_nonneg_left rim pos]

assert_no_sorry conditional
assert_no_sorry interior
assert_no_sorry crossing
assert_no_sorry falling
assert_no_sorry mismatch
end ReciprocalSeam.StandingCuts
