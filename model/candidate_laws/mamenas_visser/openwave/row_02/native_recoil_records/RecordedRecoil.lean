import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.RecordedRecoil

open scoped BigOperators

/-- One detector component of the two exit paths followed by a signed
    retained comparison. `direct` and `turned` are evaluated with the same
    linear analyzer, including any later conditional rotations. -/
noncomputable def checkedAmplitude (direct turned : ℂ) (sign : ℝ) (phase : ℂ) : ℂ :=
  let departure := (direct - Complex.I * turned) / ((2 : ℝ) : ℂ)
  let receiving := (turned - Complex.I * direct) / ((2 : ℝ) : ℂ)
  (departure + (sign : ℂ) * phase * receiving) / ((2 : ℝ) : ℂ)

/-- The odd part in the two measured phase settings reads the difference
    between the direct and turned component populations. Summing these
    identities covers a detector that keeps other components unresolved. -/
theorem kick_odd_weight (direct turned : ℂ) (sign cosine sine : ℝ) :
    Complex.normSq (checkedAmplitude direct turned sign ⟨cosine, sine⟩) -
        Complex.normSq (checkedAmplitude direct turned sign ⟨cosine, -sine⟩) =
      sign * sine * (Complex.normSq direct - Complex.normSq turned) / 4 := by
  simp [checkedAmplitude, Complex.normSq_apply, Complex.mul_re, Complex.mul_im]
  ring

/-- A record proportional to one norm-preserving output has constant weight
    on normalized inputs whenever the proportionality scalar is fixed. -/
theorem constant_record_weight {ι κ : Type*} [Fintype ι] [Fintype κ]
    (input : ι → ℂ) (output record : κ → ℂ) (scalar : ℂ)
    (normalized : ∑ i, Complex.normSq (input i) = 1)
    (preserved : ∑ j, Complex.normSq (output j) = ∑ i, Complex.normSq (input i))
    (proportional : ∀ j, record j = scalar * output j) :
    ∑ j, Complex.normSq (record j) = Complex.normSq scalar := by
  simp_rw [proportional, Complex.normSq_mul]
  rw [← Finset.mul_sum, preserved, normalized, mul_one]

end OPH.MamenasVisser.RecordedRecoil
