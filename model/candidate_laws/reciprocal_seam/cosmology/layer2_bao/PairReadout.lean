import Mathlib.Data.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Set.Function
import Mathlib.Tactic

/-!
# Finite observer-pair readout

The forecast is a histogram of jointly identified angular and spectral pair bins.
An admitted history is a comparison record for named emitters and a receiver.
Equal native projections need not fix the spectral reading associated to each
bearing. The finite example is an instrument control, not a dynamical claim
about which histories any candidate law generates.
-/

namespace ReciprocalSeam.Layer2PairReadout

open scoped BigOperators

/-- Fixed selected pairs and integer selection weights. Only the joint pair
    bins are supplied by the calibrated readout. -/
def binCount {Pair Bin : Type*} [DecidableEq Bin] (pairs : Finset Pair)
    (weight : Pair → ℕ) (pairBin : Pair → Bin) (b : Bin) : ℕ :=
  ∑ i ∈ pairs, if pairBin i = b then weight i else 0

/-- Equal calibrated joint bins for the selected pairs give the same histogram.
    This applies even if records outside the forecast window remain ambiguous. -/
theorem binCount_eq_of_agrees_on_pairs {Pair Bin : Type*} [DecidableEq Bin]
    (pairs : Finset Pair) (weight : Pair → ℕ) (x y : Pair → Bin)
    (agrees : ∀ i ∈ pairs, x i = y i) :
    binCount pairs weight x = binCount pairs weight y := by
  funext b
  apply Finset.sum_congr rfl
  intro i hi
  rw [agrees i hi]

/-- An admitted history can be replaced by its native projection exactly when
    the forecast is constant on the fibres of that projection. The decoder
    only needs to be defined on observations that could actually be recorded.
    An admitted subset of histories can be used as the domain. -/
theorem decode_iff_agrees_on_fibres {History Native Result : Type*}
    (project : History → Native) (forecast : History → Result) :
    (∃ decode : Set.range project → Result,
      ∀ h, decode ⟨project h, ⟨h, rfl⟩⟩ = forecast h) ↔
    (∀ x y, project x = project y → forecast x = forecast y) := by
  constructor
  · rintro ⟨decode, h⟩ x y hxy
    exact (h x).symm.trans ((congrArg decode (Subtype.ext hxy)).trans (h y))
  · intro h
    classical
    refine ⟨fun n => forecast (Classical.choose n.property), ?_⟩
    intro x
    apply h
    exact Classical.choose_spec
      (show project x ∈ Set.range project from ⟨x, rfl⟩)

/-- The bridge from the actual reader to a held-out histogram. The measurement
    antecedent is that the reader distinguishes every difference in joint bins
    that can occur for a selected pair, not that the reader stores every detail
    of the two emitter records. -/
theorem decode_pair_histogram {History Native Pair Bin : Type*}
    [DecidableEq Bin] (project : History → Native) (pairs : Finset Pair)
    (weight : Pair → ℕ) (read : History → Pair → Bin)
    (calibrated : ∀ x y, project x = project y → ∀ i ∈ pairs, read x i = read y i) :
    ∃ decode : Set.range project → Bin → ℕ,
      ∀ h, decode ⟨project h, ⟨h, rfl⟩⟩ = binCount pairs weight (read h) :=
  (decode_iff_agrees_on_fibres project _).mpr fun x y hxy =>
    binCount_eq_of_agrees_on_pairs pairs weight (read x) (read y) (calibrated x y hxy)

/-- Carry a finite calibration enclosure through the forecast. An eligible pair
    contributes to the lower count if its bin is forced and to the upper count
    if its bin is possible. No independence between pairs is used. -/
theorem binCount_enclosure {Pair Bin : Type*} [DecidableEq Bin]
    (pairs : Finset Pair) (weight : Pair → ℕ) (pairBin : Pair → Bin)
    (allowed : Pair → Finset Bin)
    (valid : ∀ i ∈ pairs, pairBin i ∈ allowed i) (b : Bin) :
    (∑ i ∈ pairs, if allowed i = {b} then weight i else 0)
      ≤ binCount pairs weight pairBin b ∧
    binCount pairs weight pairBin b
      ≤ ∑ i ∈ pairs, if b ∈ allowed i then weight i else 0 := by
  constructor
  · apply Finset.sum_le_sum
    intro i hi
    by_cases h : allowed i = {b}
    · have hBin : pairBin i = b := by simpa [h] using valid i hi
      simp [h, hBin]
    · simp [h]
  · apply Finset.sum_le_sum
    intro i hi
    by_cases h : pairBin i = b
    · have hAllowed : b ∈ allowed i := by simpa [h] using valid i hi
      simp [h, hAllowed]
    · simp [h]

namespace Optical

/-- A record at the receiver for one identified source line. The rest and
    observed wavelength readings are calibrated in the same effective units.
    Two records entering a pair must use the same calibrated bearing frame. -/
structure SourceReading where
  bearing : Fin 3 → ℚ
  unitBearing : ∑ k, bearing k * bearing k = 1
  observedWavelength : ℚ
  restWavelength : ℚ
  observed_pos : 0 < observedWavelength
  rest_pos : 0 < restWavelength

def wavelengthRatio (r : SourceReading) : ℚ :=
  r.observedWavelength / r.restWavelength

theorem wavelengthRatio_pos (r : SourceReading) : 0 < wavelengthRatio r :=
  div_pos r.observed_pos r.rest_pos

/-- The unsigned logarithmic spectral gap could equivalently be obtained from
    this positive ratio by taking a logarithm. The ratio keeps bins rational. -/
def spectralGap (q₁ q₂ : ℚ) : ℚ := max q₁ q₂ / min q₁ q₂

/-- A receiver can form these two joint readings without a cosmological
    distance scale or a redshift-to-distance conversion. Positivity and
    unit-bearing calibration concern actual source and receiver records. -/
def pairRead (a b : SourceReading) : ℚ × ℚ :=
  (∑ k, a.bearing k * b.bearing k,
    spectralGap (wavelengthRatio a) (wavelengthRatio b))

/-- Changing the wavelength unit of both readings used for a line leaves its
    ratio unchanged. This does not authorize an independent gain change for
    the received and reference readings used in the same ratio. -/
theorem wavelengthRatio_common_unit (r : SourceReading) {g : ℚ} (hg : 0 < g) :
    (g * r.observedWavelength) / (g * r.restWavelength) = wavelengthRatio r :=
  mul_div_mul_left _ _ hg.ne'

/-- The same positive multiplier for both normalized line ratios cancels
    from their gap. A source-specific relative gain need not cancel. -/
theorem spectralGap_common_gain {g : ℚ} (hg : 0 < g) (q₁ q₂ : ℚ) :
    spectralGap (g * q₁) (g * q₂) = spectralGap q₁ q₂ := by
  unfold spectralGap
  rw [← mul_max_of_nonneg q₁ q₂ hg.le, ← mul_min_of_nonneg q₁ q₂ hg.le]
  exact mul_div_mul_left _ _ hg.ne'

theorem spectralGap_symm (q₁ q₂ : ℚ) : spectralGap q₁ q₂ = spectralGap q₂ q₁ := by
  simp only [spectralGap, max_comm q₁ q₂, min_comm q₁ q₂]

theorem pairRead_symm (a b : SourceReading) : pairRead a b = pairRead b a := by
  simp only [pairRead, spectralGap_symm (wavelengthRatio a) (wavelengthRatio b)]
  apply congrArg (fun v : ℚ => (v, spectralGap (wavelengthRatio b) (wavelengthRatio a)))
  apply Finset.sum_congr rfl
  intro k _
  exact mul_comm _ _

/-- Once the compared input readings are actually supplied, fixed angular and
    spectral cuts determine the joint bin. This theorem supplies no input
    reading from an arrival label or a native gateway. -/
def classify (cosCut gapCut : ℚ) (a b : SourceReading) : Bool × Bool :=
  (decide ((pairRead a b).1 ≤ cosCut), decide (gapCut ≤ (pairRead a b).2))

end Optical

namespace Control

abbrev Emitter := Fin 4
abbrev Pair := Emitter × Emitter
abbrev Bin := Bool × ℕ

/-- Two calibrated bearing classes, with two named emitters on each bearing. -/
def bearing (e : Emitter) : Bool := e.val ≥ 2

/-- An artificial late instrument with two exact wavelength labels. The
    numbers are detector labels, not SI wavelengths or fitted redshifts. -/
def wavelength (swapped : Bool) (e : Emitter) : ℕ :=
  if swapped then e.val % 2 else e.val / 2

/-- The native arrival labels are retained unchanged. The stronger instrument
    also retains named bearings and the wavelength histogram but does not
    retain which emitter supplied each wavelength. -/
def separateRecords (swapped : Bool) (e : Emitter) :
    ℕ × Bool × ℕ :=
  (e.val + 1, bearing e,
    (Finset.univ.filter fun (named : Emitter) =>
      wavelength swapped named = e.val).card)

/-- The six different pairs, once each. -/
def pairs : Finset Pair :=
  {(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)}

def pairBin (swapped : Bool) (p : Pair) : Bin :=
  let a := wavelength swapped p.1
  let b := wavelength swapped p.2
  (bearing p.1 != bearing p.2, max a b - min a b)

def counts (swapped : Bool) : Bin → ℕ :=
  binCount pairs (fun _ => 1) (pairBin swapped)

theorem separate_records_equal : separateRecords false = separateRecords true := by
  funext e
  fin_cases e <;> decide

/-- The pair bins differ even though measured directions, arrival labels and
    the one-source wavelength distribution are each unchanged. -/
theorem joint_counts_disagree :
    counts false (false, 0) = 2 ∧ counts true (false, 0) = 0 ∧
    counts false (true, 1) = 4 ∧ counts true (true, 1) = 2 := by
  decide

theorem all_joint_counts :
    [counts false (false, 0), counts false (false, 1),
      counts false (true, 0), counts false (true, 1)] = [2, 0, 0, 4] ∧
    [counts true (false, 0), counts true (false, 1),
      counts true (true, 0), counts true (true, 1)] = [0, 2, 2, 2] := by
  decide

/-- A separate calibration of the wavelength counts and bearing labels does
    not supply the missing joint readout on this finite instrument. -/
theorem no_decoder_from_separate_records :
    ¬ (∃ decode : Set.range separateRecords → Bin → ℕ,
      ∀ h, decode ⟨separateRecords h, ⟨h, rfl⟩⟩ = counts h) := by
  intro h
  have hCounts := (decode_iff_agrees_on_fibres separateRecords counts).mp h
    false true separate_records_equal
  have hBin := congrFun hCounts (false, 0)
  rw [joint_counts_disagree.1, joint_counts_disagree.2.1] at hBin
  contradiction

end Control
end ReciprocalSeam.Layer2PairReadout
