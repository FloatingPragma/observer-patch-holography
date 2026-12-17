import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Mathlib.Util.AssertNoSorry

/-! The regional entropy, independent ordinary calibration and proper rim
observation must be made on the *same* matched volume and conventions. The
ordinary comparison fixes the gain before any held measurement is used. -/

namespace V5Common.Return

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative

/-- q is the transfer estimate including any measured change in conditional entropy.
    loss is a surveyed area deficit, opposite in sign to the area variation a. -/
theorem matched {b ref gain q loss s a ed eh er : ℝ}
    (hb : 0 < b) (hg : 0 < gain) (cal : ref = gain*b)
    (compare : |b*q-ref*loss| ≤ b*ed)
    (regional : |s-q| ≤ eh) (rim : |a+loss| ≤ er) :
    |s+gain*a| ≤ eh+gain*er+ed := by
  have impact : |q-gain*loss| ≤ ed := by
    apply le_of_mul_le_mul_left _ hb
    calc
      b * |q - gain*loss| = |b*(q - gain*loss)| := by rw [abs_mul, abs_of_pos hb]
      _ = |b*q-ref*loss| := by rw [cal]; congr 1; ring
      _ ≤ b*ed := compare
  have geom : |gain*(a+loss)| ≤ gain*er := by
    rw [abs_mul, abs_of_pos hg]
    exact mul_le_mul_of_nonneg_left rim hg.le
  rw [abs_le] at impact regional geom ⊢
  constructor <;> linarith

/-- The finite sign is already useful before a tensor reconstruction. -/
theorem contraction {gain s a e : ℝ} (hg : 0 < gain)
    (stationary : |s+gain*a| ≤ e) (resolved : e < s) : a < 0 := by
  by_contra! hn
  linarith [(abs_le.mp stationary).2, mul_nonneg hg.le hn]

/-- With b the independently measured positive ordinary deficit, replace the
    stationarity hypothesis of the OPH tensor theorem by comparisons of readings.
    The two small-ball identifications and their error budgets stay explicit. -/
theorem from_records (G T : Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (s a q loss : Fin 10 → ℝ) (Λ gain ℓ eb ea ed eh er b ref : ℝ)
    (hg : 0 < gain) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea)
    (hed : 0 ≤ ed) (heh : 0 ≤ eh) (her : 0 ≤ er)
    (hb : 0 < b) (cal : ref = gain*b)
    (bulk : ∀ r, |s r-2*Real.pi*coefficient ℓ*quadOf T (probes r)| ≤ eb)
    (curvature : ∀ r, |a r+coefficient ℓ*(quadOf G (probes r)-Λ)| ≤ ea)
    (compare : ∀ r, |b*q r-ref*loss r| ≤ b*ed)
    (regional : ∀ r, |s r-q r| ≤ eh)
    (rim : ∀ r, |a r+loss r| ≤ er) (i j : Fin 4) :
    |residual G T Λ gain i j| ≤
      17/8*((eb+gain*ea+(eh+gain*er+ed))/(gain*coefficient ℓ)) := by
  refine small_ball_tensor_bound G T hG hT s a Λ gain ℓ eb ea (eh+gain*er+ed)
    hg hℓ heb hea (by positivity) bulk curvature ?_ i j
  exact fun r => matched hb hg cal (compare r) (regional r) (rim r)

assert_no_sorry matched
assert_no_sorry contraction
assert_no_sorry from_records
#print axioms from_records
end V5Common.Return
