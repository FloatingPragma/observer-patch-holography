/-
The area contrast that the closing relation of gate G4 assigns to two home-load words of one region, and the
candidate predictions for a ruler on the cut of owners 1 and 25 of the complete Level 1 sphere. Check from the
RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/experiments/edge_record/EdgeRecord.lean)

The closing relation is `log d - η A = c + λ V` for an interior word with `d` exterior completions, rim area `A`
and volume `V` (spacetime paper, `tab:rs-premises`, G4). Each word obeys it within its own residual bound.
(1) `area_contrast`: at one volume, `η (A₁ - A₀)` equals the difference of the log counts within the summed
    bounds. This is `PrimaryReferenceSelection.signed_sum_area_contrast` of the library for arbitrary counts.
(2) `equal_counts_predict_equal_areas`: a record with one count at both words predicts equal areas for every
    `η ≠ 0`. A ruler that reads different areas for the two words excludes that record.
(3) Four predictions for the registered word (area `aA`) and the all-single word (area `aB`). The counts are
    hypotheses, taken from edge-record.json beside this file: 16, 4 and 1 against 1 for three bookings of the
    two-ended record, and 4 against 25 for the exposed stocks under the declared alphabet with five labels per
    single. With one label per single the exposed stocks count 4 against 1, the case `coin_reader_booking`.
The library holds the statement that this record applies to a count of the wiring: words with one area and
one volume and different counts obey the relation for no calibration
(`DecoderPremiseGates.equal_geometry_calibration_requires_equal_fibres`), with the residual floor
`Quantitative.shared_area_error_floor`. No statement below identifies an area.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

namespace ReciprocalSeam.EdgeRecord

/-- Two words at one volume, each within its residual bound of the closing relation: the area contrast is
the difference of the log counts within the summed bounds. -/
theorem area_contrast (d₀ d₁ A₀ A₁ V η c lam e₀ e₁ : ℝ)
    (h₀ : |Real.log d₀ - η * A₀ - c - lam * V| ≤ e₀)
    (h₁ : |Real.log d₁ - η * A₁ - c - lam * V| ≤ e₁) :
    |η * (A₁ - A₀) - (Real.log d₁ - Real.log d₀)| ≤ e₀ + e₁ := by
  rw [abs_le] at h₀ h₁ ⊢
  constructor <;> linarith [h₀.1, h₀.2, h₁.1, h₁.2]

/-- A record with the same count at both words predicts equal areas at one volume, for every nonzero
calibration. -/
theorem equal_counts_predict_equal_areas (d A₀ A₁ V η c lam : ℝ) (hη : η ≠ 0)
    (h₀ : Real.log d - η * A₀ = c + lam * V) (h₁ : Real.log d - η * A₁ = c + lam * V) : A₀ = A₁ := by
  have h : η * A₀ = η * A₁ := by linarith
  exact mul_left_cancel₀ hη h

/-- The complete two-ended record with the inside ends' readings booked as edge: 16 completions at the
registered word and 1 at the all-single word. -/
theorem complete_record_as_edge (aA aB V η c lam eA eB : ℝ)
    (registered : |Real.log 16 - η * aA - c - lam * V| ≤ eA)
    (single : |Real.log 1 - η * aB - c - lam * V| ≤ eB) :
    |η * (aA - aB) - Real.log 16| ≤ eA + eB := by
  have h := area_contrast 1 16 aB aA V η c lam eB eA single registered
  rw [Real.log_one, sub_zero] at h
  linarith

/-- The booking of the registered coin reader: 4 completions against 1. The exposed stocks with one label
per single give the same counts. -/
theorem coin_reader_booking (aA aB V η c lam eA eB : ℝ)
    (registered : |Real.log 4 - η * aA - c - lam * V| ≤ eA)
    (single : |Real.log 1 - η * aB - c - lam * V| ≤ eB) :
    |η * (aA - aB) - Real.log 4| ≤ eA + eB := by
  have h := area_contrast 1 4 aB aA V η c lam eB eA single registered
  rw [Real.log_one, sub_zero] at h
  linarith

/-- The inside ends' own readings booked as interior: one completion at both words, and equal areas within
the summed bounds. -/
theorem inside_readings_as_interior (aA aB V η c lam eA eB : ℝ)
    (registered : |Real.log 1 - η * aA - c - lam * V| ≤ eA)
    (single : |Real.log 1 - η * aB - c - lam * V| ≤ eB) :
    |η * (aA - aB)| ≤ eA + eB := by
  have h := area_contrast 1 1 aB aA V η c lam eB eA single registered
  rw [sub_self, sub_zero] at h
  linarith

/-- The exposed stocks under the declared alphabet with five labels per single: 4 label words at the
registered word and 25 at the all-single word. -/
theorem exposed_stocks_five_labels (aA aB V η c lam eA eB : ℝ)
    (registered : |Real.log 4 - η * aA - c - lam * V| ≤ eA)
    (single : |Real.log 25 - η * aB - c - lam * V| ≤ eB) :
    |η * (aA - aB) + Real.log (25 / 4)| ≤ eA + eB := by
  have h := area_contrast 25 4 aB aA V η c lam eB eA single registered
  have e : Real.log (25 / 4 : ℝ) = Real.log 25 - Real.log 4 :=
    Real.log_div (by norm_num) (by norm_num)
  rw [e]
  have r : η * (aA - aB) + (Real.log 25 - Real.log 4) = η * (aA - aB) - (Real.log 4 - Real.log 25) := by
    ring
  rw [r]
  linarith

end ReciprocalSeam.EdgeRecord

#print axioms ReciprocalSeam.EdgeRecord.area_contrast
#print axioms ReciprocalSeam.EdgeRecord.equal_counts_predict_equal_areas
#print axioms ReciprocalSeam.EdgeRecord.complete_record_as_edge
#print axioms ReciprocalSeam.EdgeRecord.coin_reader_booking
#print axioms ReciprocalSeam.EdgeRecord.inside_readings_as_interior
#print axioms ReciprocalSeam.EdgeRecord.exposed_stocks_five_labels
