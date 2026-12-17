import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Util.AssertNoSorry

/-! An independent lower bound on rim capacity, tight only at the
reference, suffices. No area response is a hypothesis. -/
namespace V5Common.Capacity

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative
open scoped Topology

/-- V is proper volume. A is independently reconstructed proper area.
    C is remaining exterior information in nats. b is a fixed occupied
    budget, chosen independently of the attempted transfers. -/
theorem tight {V A C : ℝ → ℝ} {η b s a : ℝ}
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), V t = V 0)
    (fits : ∀ᶠ t in 𝓝 (0 : ℝ), C t + b ≤ η * A t)
    (full : C 0 + b = η * A 0)
    (count : HasDerivAt C (-s) 0) (rim : HasDerivAt A a 0) :
    s + η*a = 0 := by
  have h := StationarityReadout.saturated_ceiling_on_fixed_volume_path
    V C A (fun _ => -b) (-η) (-s) a fixed
    (fits.mono (fun t ht => by dsimp; linarith))
    (by dsimp; linarith) count rim
  linarith

/-- Even if an affine mixture has spare capacity, the two nonnegative
    unused budgets bound the residual by twice their mean at equilibrium. -/
theorem spare {η b left right e : ℝ}
    (fitsL : Real.log 2 + b ≤ η*left) (fitsR : b ≤ η*right)
    (mean : (η*left + η*right - 2*b - Real.log 2)/2 ≤ e) :
    |Real.log 2 + η*(right-left)| ≤ 2*e := by
  rw [abs_le]
  constructor <;> linarith

/-- Same source and fixed-volume ball in each of OPH's ten frames.
    The two moment equalities are physical calibration premises.
    At the sharp fork C = log(2)*(1-p) and s = log(2)*p'. -/
theorem einstein (G T : Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (V A C : Fin 10 → ℝ → ℝ) (b s a : Fin 10 → ℝ) (Λ η ℓ : ℝ)
    (hg : 0 < η) (hl : 0 < ℓ)
    (fixed : ∀ r, ∀ᶠ t in 𝓝 (0 : ℝ), V r t = V r 0)
    (fits : ∀ r, ∀ᶠ t in 𝓝 (0 : ℝ), C r t + b r ≤ η * A r t)
    (full : ∀ r, C r 0 + b r = η * A r 0)
    (count : ∀ r, HasDerivAt (C r) (-s r) 0)
    (rim : ∀ r, HasDerivAt (A r) (a r) 0)
    (bulk : ∀ r, s r = 2*Real.pi*coefficient ℓ*quadOf T (probes r))
    (geometry : ∀ r, a r = -coefficient ℓ*(quadOf G (probes r)-Λ))
    (i j : Fin 4) : residual G T Λ η i j = 0 := by
  have stationary (r : Fin 10) : s r + η*a r = 0 :=
    tight (fixed r) (fits r) (full r) (count r) (rim r)
  have hx := small_ball_tensor_bound G T hG hT s a Λ η ℓ 0 0 0
    hg hl le_rfl le_rfl le_rfl
    (fun r => by rw [bulk r, sub_self, abs_zero])
    (fun r => by rw [geometry r, neg_mul, neg_add_cancel, abs_zero])
    (fun r => by rw [stationary r, abs_zero]) i j
  simpa using hx

assert_no_sorry tight
assert_no_sorry spare
assert_no_sorry einstein
#print axioms einstein
end V5Common.Capacity
