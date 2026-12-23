import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall

/- One measured entropy sector, one observer. All maps to physical units are explicit. -/
namespace Hinge.Four
open OPH.EinsteinBranch.Quantitative

/-- An arbitrary normalized tangent to the six opening frequencies.
    Endpoints ab, cd register 210. The four middle releases register 208.
    The observable exterior bits are 0, 2, 2, 2, 2, 0.
    The first variation of H(X) at frequencies (1,4,1)/6
    is (-log 4) times the change in the middle probability. -/
theorem panel (p q r s t u E B dS : ℝ)
    (norm : p + q + r + s + t + u = 0)
    (power : E = 210*(p+u)+208*(q+r+s+t))
    (exterior : B = 2*(q+r+s+t))
    (variation : dS = -(2*Real.log 2)*(q+r+s+t)) :
    dS = Real.log 2 * E ∧ dS + Real.log 2 * B = 0 := by
  have h : E = -2*(q+r+s+t) := by linarith
  constructor
  · rw [variation,h]
    ring
  · rw [variation,exterior]
    ring

/-- No separate stationarity assumption if the same record comparison
    calibrates the measured physical area at matched proper volume. -/
theorem one_observer (E B dS a Z T η ℓ eb ea ek : ℝ)
    (hη : 0 < η) (hℓ : 0 < ℓ)
    (first : dS = Real.log 2 * E)
    (balance : dS + Real.log 2 * B = 0)
    (source : |Real.log 2 * E - 2*Real.pi*coefficient ℓ*T| ≤ eb)
    (area : |a + coefficient ℓ*Z| ≤ ea)
    (matched : |η*a - Real.log 2 * B| ≤ ek) :
    |Z - (2*Real.pi/η)*T| ≤ (eb+η*ea+ek)/(η*coefficient ℓ) := by
  have hb : |dS - 2*Real.pi*coefficient ℓ*T| ≤ eb := by rw [first]; exact source
  have ha : |a + coefficient ℓ*(Z-0)| ≤ ea := by simpa only [sub_zero] using area
  have hs : |dS + η*a| ≤ ek := by
    rw [show dS+η*a = η*a-Real.log 2 * B by linarith]
    exact matched
  simpa only [sub_zero] using residual_bound dS a Z T 0 η ℓ eb ea ek hη hℓ hb ha hs

/-- In the specified null-scalar sector, if geometry and source are independently
    known to be multiples of the same null square, one timelike contraction
    suffices. The assumptions expose where this shortcut fails for other stresses. -/
theorem null_transfer (z t c p e : ℝ) (n : Fin 4 → ℝ)
    (hp : 0 < p) (i j : Fin 4)
    (one : |z*p^2-c*(t*p^2)| ≤ e) :
    |z*n i*n j-c*(t*n i*n j)| ≤ e / p^2 * |n i*n j| := by
  have h : |z-c*t| ≤ e / p^2 := by
    apply (le_div_iff₀ (pow_pos hp 2)).mpr
    have g : 0 ≤ p^2 := sq_nonneg _
    rw [← abs_of_nonneg g, ← abs_mul, show (z-c*t)*p^2 = z*p^2-c*(t*p^2) by ring]
    exact one
  rw [show z*n i*n j-c*(t*n i*n j) = (z-c*t)*(n i*n j) by ring, abs_mul]
  exact mul_le_mul_of_nonneg_right h (abs_nonneg _)

#print axioms panel
#print axioms one_observer
#print axioms null_transfer
end Hinge.Four
