import ObserverPatchHolography.EinsteinBranch.Entropy
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! An instance of the OPH finite first law on the actual three independent
    transfers between four sharp terminal readings.  No geometric area,
    stress tensor, physical inverse temperature, or cosmological term is supplied. -/

namespace V5Common.Register

open OPH.EinsteinBranch

noncomputable section

/-- The coordinates are changes of A, B and D. The C change is forced by total mass. -/
abbrev V := ℝ × ℝ × ℝ

def a : V →ₗ[ℝ] ℝ := LinearMap.fst ℝ ℝ (ℝ × ℝ)
def b : V →ₗ[ℝ] ℝ := (LinearMap.fst ℝ ℝ ℝ).comp (LinearMap.snd ℝ ℝ (ℝ × ℝ))
def d : V →ₗ[ℝ] ℝ := (LinearMap.snd ℝ ℝ ℝ).comp (LinearMap.snd ℝ ℝ (ℝ × ℝ))
def c : V →ₗ[ℝ] ℝ := -(a+b+d)
def inner : V →ₗ[ℝ] ℝ := b+d
def outer : V →ₗ[ℝ] ℝ := a+c
def pulse : V →ₗ[ℝ] ℝ := (Real.pi/4) • inner
def flips : V →ₗ[ℝ] ℝ := (1/2 : ℝ) • outer

/-- B and D distinguish their alternatives. Under AC either of two exterior
    histories contributes to the same local record. -/
def words (x : ℝ) : CentralSectorData Bool where
  probability := fun inside => if inside then x else 1-x
  blockEntropy := fun inside => if inside then Real.log 2 else 0
  edgeDim := fun inside => if inside then 1 else 2

theorem count_at (x : ℝ) : edgeEntropy (words x) = (1-x)*Real.log 2 := by
  simp [words, edgeEntropy]

def center (v : V) : CentralWeightVariation Bool where
  deltaProbability := fun side => if side then inner v else outer v
  edgeDim := (words (1/2)).edgeDim
  centralWeight := fun side => if side then 0 else Real.log 2

theorem normalized (v : V) : EdgeNormalization (center v) := by
  intro side
  cases side <;> simp [center, words]

theorem exterior (v : V) :
    centralVariation (center v) = edgeEntropyVariation (center v) ∧
    edgeEntropyVariation (center v) = 2*Real.log 2*flips v := by
  refine ⟨centralVariation_eq_edgeEntropyVariation _ (normalized v), ?_⟩
  simp [center, words, edgeEntropyVariation, flips]
  ring

/-- The three observables in the split are computed on different registers.
    The total four-word surprisal is log 4. The D register contributes the
    entropy slope log 2 per unit inner transfer. See Fork.full_slope. -/
def measured : FiniteFirstLawData V where
  entropyDifferential := Real.log 2 • inner + Real.log 2 • outer
  modularPairing := Real.log 4 • (inner + outer)
  bulkPairing := ((4*Real.log 2/Real.pi)/(2*Real.pi)) • pulse
  centralPairing := (2*Real.log 2) • flips
  edgeDifferential := Real.log 2 • outer

theorem passes : FiniteFirstLawPremises measured := by
  have hπ := Real.pi_pos
  refine ⟨?_, ?_, ?_⟩
  · apply LinearMap.ext
    intro v
    simp [measured, inner, outer, c]
    ring
  · apply LinearMap.ext
    intro v
    simp [measured, flips, pulse, inner, outer, c]
    field_simp
    ring
  · apply LinearMap.ext
    intro v
    simp [measured, flips]
    ring

theorem balance (v : V) :
    2*Real.pi*measured.bulkPairing v + edgeEntropyVariation (center v) = 0 := by
  have h := finite_bulk_edge_central_first_law measured passes v
  have eq : measured.edgeDifferential v = edgeEntropyVariation (center v) := by
    rw [(exterior v).2]
    simp [measured, flips]
    ring
  rw [← eq, ← h]
  simp [measured, outer, inner, c]
  ring

/-- At fixed inside fraction x the local maximum is (1-x,x/2,x/2).
    Differentiate the three probabilities at 1/2 at unit speed in x. -/
def envelope : MaxEntTangent where
  entropyRate := -(1 + Real.log (1/2))*(-1) -
    (1 + Real.log (1/4))*(1/2) - (1 + Real.log (1/4))*(1/2)
  constraintRate := 1/2 + 1/2
  normalizationRate := -1 + 1/2 + 1/2
  multiplier := Real.log 2
  normalizationMultiplier := -1 - Real.log (1/2)

theorem envelope_passes : MaxEntEnvelopePremises envelope := by
  have hh : Real.log (1/2) = -Real.log 2 := by rw [one_div, Real.log_inv]
  have hq : Real.log (1/4) = -(Real.log 2 + Real.log 2) := by
    rw [one_div, Real.log_inv, show (4 : ℝ) = 2*2 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
  unfold MaxEntEnvelopePremises envelope
  simp only [hh, hq]
  refine ⟨by norm_num, by norm_num, ?_⟩
  ring

theorem slope : envelope.entropyRate = Real.log 2 :=
  maxEnt_envelope_identity envelope envelope_passes

assert_no_sorry passes
assert_no_sorry exterior
assert_no_sorry balance
assert_no_sorry envelope_passes
#print axioms balance
#print axioms slope

end
end V5Common.Register
