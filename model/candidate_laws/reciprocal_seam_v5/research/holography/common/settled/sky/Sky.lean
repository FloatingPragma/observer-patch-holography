import ObserverPatchHolography.EinsteinBranch.Entropy
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Util.AssertNoSorry

/-! The output register includes its central Shannon term. A is the full
angular area from the two transverse Fisher measurements. The reference
selector is hidden on this register. -/
namespace V5Common.Sky

open OPH.EinsteinBranch
noncomputable section

def arm (x : ℝ) : CentralSectorData Bool where
  probability := fun outside => if outside then x else 1-x
  blockEntropy := fun outside => if outside then 0 else Real.log 4
  edgeDim := fun outside => if outside then 4 else 1

def side (t t₀ : ℝ) := (1+t-t₀)/2

theorem outside (t t₀ : ℝ) :
    edgeEntropy (arm (side t t₀)) = (1+t-t₀)*Real.log 2 := by
  have l : Real.log 4 = 2*Real.log 2 := by
    rw [show (4:ℝ)=2*2 by norm_num, Real.log_mul (by norm_num) (by norm_num), two_mul]
  simp [edgeEntropy, arm, side, l]
  ring

/-- Separate calibrations. g is the angular scale squared, q the exterior
    opportunity, r the single axis contrast. Matched incidence is required. -/
theorem capacity {g η q r A t t₀ : ℝ}
    (fisher : A = 4*Real.pi*g*q*r^2) (echo : t = q*r^2)
    (calibration : η*(4*Real.pi*g) = Real.log 2) :
    edgeEntropy (arm (side t t₀)) = (1-t₀)*Real.log 2 + η*A := by
  rw [outside, fisher, echo, ← calibration]
  ring

theorem central_entropy {f : ℝ → ℝ} {d : ℝ} (hf : HasDerivAt f d 0)
    (h : f 0 = 1/2) :
    HasDerivAt (fun t => bulkEntropy (arm (f t))) (-d*Real.log 4) 0 := by
  have h1 := (hasDerivAt_const (0:ℝ) (1:ℝ)).sub hf
  have hf0 : f 0 ≠ 0 := by rw [h]; norm_num
  have h10 : (fun t => 1-f t) 0 ≠ 0 := by simp only [h]; norm_num
  have dh := ((hf.mul (hf.log hf0)).add (h1.mul (h1.log h10))).neg
  have total := dh.add (h1.mul_const (Real.log 4))
  convert total using 1
  · funext t
    simp [bulkEntropy, shannonTerm, arm]
  · simp only [Pi.sub_apply, h]
    rw [show (1:ℝ)-1/2=1/2 by norm_num]
    ring

/-- From the measured return and the two angular lengths to stationarity
    of the OPH bulk entropy plus the measured angular area term. -/
theorem stationarity {q r A t : ℝ → ℝ} {g η dt : ℝ}
    (fisher : ∀ z, A z = 4*Real.pi*g*q z*(r z)^2)
    (echo : ∀ z, t z = q z*(r z)^2)
    (calibration : η*(4*Real.pi*g) = Real.log 2)
    (dv : HasDerivAt t dt 0) :
    HasDerivAt (fun z => bulkEntropy (arm (side (t z) (t 0))) + η*A z) 0 0 := by
  have ds : HasDerivAt (fun z => side (t z) (t 0)) (dt/2) 0 := by
    unfold side
    exact ((dv.const_add 1).sub_const (t 0)).div_const 2
  have h := central_entropy ds (by unfold side; ring)
  have he : ∀ z, η*A z = Real.log 2*t z := by
    intro z
    rw [fisher, echo, ← calibration]
    ring
  simp_rw [he]
  convert h.add (dv.const_mul (Real.log 2)) using 1
  rw [show (4:ℝ)=2*2 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
  ring


/-- Fixed volume. y = sin χ, c = cos χ, b = χ - sin χ cos χ.
    v is the derivative of the moving rim angle per unit transfer. -/
theorem fixed_volume {q y c b v : ℝ} (hy : 0 < y)
    (volume : 4*q*y^2*v = 3*b) :
    -y^2+2*q*y*c*v = -(y^2-3*c*b/(2*y)) := by
  field_simp
  linarith [congrArg (fun x : ℝ => c*x) volume]

/-- Normal component on the constant curvature family. The time ratio and
    shell support are physical premises. χ enters the integral through w. -/
theorem normal {a τ k G g q w ρ : ℝ}
    (ha : 0 < a) (hτ : 0 < τ) (hq : 0 < q)
    (radius : a^2 = g*q)
    (time : τ*Real.log 2 = 2*Real.pi*a*k)
    (source : ρ*(4*Real.pi*a^3/3)*τ = k)
    (gain : G*Real.log 2 = Real.pi*g) :
    (2*Real.pi)*(4*Real.pi*a^4/3*w)*ρ = Real.log 2*w ∧
    8*Real.pi*G*ρ = 3/(a^2*q) := by
  have hπ := Real.pi_pos
  have h : 2*Real.pi*a*ρ*(4*Real.pi*a^3/3) = Real.log 2 := by
    apply mul_right_cancel₀ hτ.ne'
    calc
      _ = 2*Real.pi*a*(ρ*(4*Real.pi*a^3/3)*τ) := by ring
      _ = _ := by rw [source, ← time]; ring
  constructor
  · rw [← h]; ring
  · have eq := gain
    rw [← h] at eq
    apply (eq_div_iff (by positivity : a^2*q ≠ 0)).2
    apply mul_left_cancel₀ (show Real.pi*a^2 ≠ 0 by positivity)
    calc
      _ = 3*q*(G*(2*Real.pi*a*ρ*(4*Real.pi*a^3/3))) := by ring
      _ = _ := by rw [eq, radius]; ring

assert_no_sorry capacity
assert_no_sorry stationarity
assert_no_sorry fixed_volume
assert_no_sorry normal
#print axioms stationarity
#print axioms normal

end
end V5Common.Sky
