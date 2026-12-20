import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

/-!
# One fresh comparison, two observed pulse settings

All probabilities below are conditional on the other inputs. The
calibration and the coincidence of the exterior reports are checked
separately. The reference has equal preparation weights.
-/

namespace UnisonReply.Rim

open Real
open scoped Topology

noncomputable section

def priority (qi qj meter hi hj : ℝ) :=
  (qi - qj) * meter - |qi - qj| * (1 + hi + hj) / 2

/-- At equal loads the last sign cannot influence either ranking. -/
theorem silent (q meter hi hj hi' hj' : ℝ) :
    priority q q meter hi hj = priority q q meter hi' hj' := by
  simp [priority]

/-- The pulse and the sign distinguish the four source records.
The chain rule for entropy gives this function near the reference. -/
def source (p q t : ℝ) :=
  binEntropy (1/2 + t) + (1/2 - t) * binEntropy p + (1/2 + t) * binEntropy q

theorem slope (p q : ℝ) : HasDerivAt (source p q) (binEntropy q - binEntropy p) 0 := by
  have ha := (hasDerivAt_id' (0 : ℝ)).const_add ((1:ℝ)/2)
  have hb := (hasDerivAt_const (0 : ℝ) ((1:ℝ)/2)).sub (hasDerivAt_id' (0:ℝ))
  have hc := (hasDerivAt_binEntropy (by norm_num : (1:ℝ)/2 + 0 ≠ 0)
    (by norm_num : (1:ℝ)/2 + 0 ≠ 1)).comp 0 ha
  have hd := (hc.add (hb.mul_const (binEntropy p))).add (ha.mul_const (binEntropy q))
  unfold source
  convert hd using 1
  norm_num [Function.comp_def, show (1:ℝ) - 1 / 2 = 1/2 by norm_num]
  ring

/-- Calibration can move throughout the two stated intervals. -/
theorem gap {p q : ℝ} (hp : 0.83 ≤ p) (hp' : p ≤ 0.84)
    (hq : 0.01 ≤ q) (hq' : q ≤ 0.02) :
    binEntropy q < binEntropy p := by
  rw [← binEntropy_one_sub p]
  have h : (2:ℝ)⁻¹ = 1/2 := by norm_num
  apply binEntropy_strictMonoOn
  · constructor <;> linarith
  · constructor <;> linarith
  · linarith

/-- Required independent response at fixed volume, for any admissible
survey, including nonlinear decoders of distributions. -/
theorem required {p q : ℝ} (vol area ceiling : ℝ → ℝ) (η da : ℝ)
    (fixed : ∀ᶠ t in 𝓝 (0:ℝ), vol t = vol 0)
    (bound : ∀ᶠ t in 𝓝 (0:ℝ), source p q t + η * area t ≤ ceiling (vol t))
    (sat : source p q 0 + η * area 0 = ceiling (vol 0))
    (ha : HasDerivAt area da 0) :
    η * da = binEntropy p - binEntropy q := by
  have h := OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
    vol (source p q) area ceiling η _ _ fixed bound sat (slope p q) ha
  linarith

/-- An identical exterior report gives a constant survey for every
deterministic function of that report. This also covers a function of
the identical point distribution. -/
theorem exterior {p q : ℝ} (hp : 0.83 ≤ p) (hp' : p ≤ 0.84)
    (hq : 0.01 ≤ q) (hq' : q ≤ 0.02) (volume area η : ℝ) (ceiling : ℝ → ℝ)
    (bound : ∀ᶠ t in 𝓝 (0:ℝ), source p q t + η * area ≤ ceiling volume) :
    source p q 0 + η * area ≠ ceiling volume := by
  intro sat
  have h := required (p := p) (q := q) (fun _ => volume) (fun _ => area)
    ceiling η 0 (Filter.Eventually.of_forall fun _ => rfl) bound sat
    (hasDerivAt_const (0:ℝ) area)
  linarith [gap hp hp' hq hq']

/-- Pulse probabilities p and q, and two possible readings a and b.
The area assigned before mixing need not be linear in a count. -/
def meanRead (p q a b t : ℝ) :=
  (1/2 - t) * (p * a + (1 - p) * b) + (1/2 + t) * (q * a + (1 - q) * b)

theorem mean_slope (p q a b : ℝ) :
    HasDerivAt (meanRead p q a b) ((p-q)*(b-a)) 0 := by
  have ha := (hasDerivAt_id' (0:ℝ)).const_add ((1:ℝ)/2)
  have hb := (hasDerivAt_const (0:ℝ) ((1:ℝ)/2)).sub (hasDerivAt_id' (0:ℝ))
  unfold meanRead
  convert (hb.mul_const (p*a+(1-p)*b)).add (ha.mul_const (q*a+(1-q)*b)) using 1
  ring

/-- The two actual neighbour counts share one endpoint. Balance on
both admitted variations forces the calibration to lose a distinction. -/
theorem plateau (f : ℕ → ℝ) (s k : ℝ) (nonzero : s ≠ 0)
    (first : k * (f 39 - f 32) = s) (second : k * (f 39 - f 35) = s) :
    f 32 = f 35 := by
  have hk : k ≠ 0 := by
    intro hk
    apply nonzero
    rw [← first, hk, zero_mul]
  have he := mul_left_cancel₀ hk (first.trans second.symm)
  linarith

/-- Best possible worst residual of an affine area calibration, in
entropy per unit shift of preparation weight. k includes all gains. -/
theorem error_floor (s k : ℝ) :
    3 * |s| ≤ 11 * max |7*k-s| |4*k-s| := by
  let m := max |7*k-s| |4*k-s|
  have h := abs_le.mp (show |7*k-s| ≤ m from le_max_left _ _)
  have g := abs_le.mp (show |4*k-s| ≤ m from le_max_right _ _)
  change 3 * |s| ≤ 11 * m
  rcases le_total 0 s with pos | neg
  · rw [abs_of_nonneg pos]
    linarith
  · rw [abs_of_nonpos neg]
    linarith

assert_no_sorry mean_slope
assert_no_sorry plateau
assert_no_sorry error_floor
assert_no_sorry silent
assert_no_sorry slope
assert_no_sorry gap
assert_no_sorry required
assert_no_sorry exterior
end
end UnisonReply.Rim
