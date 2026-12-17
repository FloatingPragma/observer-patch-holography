import Exposure
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-! The calibrated three-outcome algebra at the eight-home receiver. -/
namespace V5Common.Modular

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative
open V5Common.Window
noncomputable section

def active : Fin 3 → ℝ := ![1,1,0]
def report (p : ℝ) : Fin 3 → ℝ := ![p/2,p/2,1-p]
def change (α : ℝ) : Fin 3 → ℝ := ![α/2,α/2,-α]
def gap (i : Fin 3) := -Real.log (report (1/2) i) + Real.log (report (1/2) 2)

theorem spectrum (i : Fin 3) : gap i = Real.log 2 * active i := by
  have lg : Real.log (1/4) = 2 * Real.log (1/2) := by
    rw [show (1:ℝ)/4 = (1/2)^2 by norm_num, Real.log_pow]
    norm_num
  have half : Real.log (1/2) = -Real.log 2 := by
    rw [one_div, Real.log_inv]
  have alt : (1:ℝ)/2/2 = 1/4 := by norm_num
  have sub : (1:ℝ)-1/2 = 1/2 := by norm_num
  have occupied : -Real.log (1/2/2) + Real.log (1-1/2) = Real.log 2 * 1 := by
    rw [alt, sub, lg, half]
    ring
  fin_cases i
  · exact occupied
  · exact occupied
  · change -Real.log (1-1/2)+Real.log (1-1/2) = Real.log 2 * 0
    ring

theorem price (α k : ℝ) :
    ∑ i, change α i * (2*k*active i) = 2*k*α := by
  simp [change, active, Fin.sum_univ_succ]
  ring

def step (k : ℝ) := 2*k/Real.log 2

theorem calibrated (k : ℝ) (i : Fin 3) :
    step k * gap i = 2*k*active i := by
  have nz := (Real.log_pos (by norm_num : (1:ℝ) < 2)).ne'
  rw [spectrum]
  unfold step
  field_simp

/-- One calibrated interval contains both complementary exposures.
    Its conversion to central proper time requires the static modular
    correspondence on the same algebra. -/
theorem modularWindow {K T : Mat 3} {L η a k E ℓ Δ : ℝ}
    {q r h : Fin 10 → ℝ → ℝ} {α b : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (hη : 0 < η) (hℓ : 0 < ℓ) (ha : 0 < a) (hk : 0 < k)
    (cal : η*(4*Real.pi*L^2) = Real.log 2)
    (ruler : L^2 = 2*a^2)
    (proper : Δ = 2*Real.pi*a*step k)
    (weight : coefficient ℓ = 4*Real.pi*a^4/3*(9/16-2*E))
    (guard : ∀ i t, q i t = 1-2*h i t)
    (hit : ∀ i, HasDerivAt (h i) (α i/2) 0)
    (q₀ : ∀ i, q i 0 = 1/2) (r₀ : ∀ i, r i 0 = 3/4)
    (dr : ∀ i, HasDerivAt (r i) (b i) 0)
    (fixed : ∀ i, 4*q i 0*r i 0^2*b i = 3*E*α i)
    (localAction : ∀ i, quadOf T (directions i)*(4*Real.pi*a^3/3)*Δ =
      ∑ j, change (α i) j * (2*k*active j))
    (static : ∀ i, quadOf K (directions i)*a^2 = 6*α i)
    (i j : Fin 4) :
    OPH.EinsteinBranch.Quantitative.residual K T 0 η i j = 0 := by
  have hl := Real.log_pos (by norm_num : (1:ℝ) < 2)
  have duration : 0 < Δ/2 := by rw [proper]; unfold step; positivity
  have clock : Δ/2*Real.log 2 = 2*Real.pi*a*k := by
    rw [proper]
    unfold step
    field_simp
  refine fromExposure hK hT hη hℓ ha duration hk cal ruler clock weight
    guard hit q₀ r₀ dr fixed ?_ static i j
  intro u
  have observed := localAction u
  rw [price] at observed
  linear_combination observed/2

assert_no_sorry calibrated
assert_no_sorry modularWindow
#print axioms calibrated
#print axioms modularWindow

end
end V5Common.Modular
