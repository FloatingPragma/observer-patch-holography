import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.LinkRecoil

/-- A unit phase plate preserves the weight of a resolved placement.
    The amplitude can include any conditional branch of a later local reader. -/
theorem phase_only_population {cosine sine : ℝ}
    (unit : cosine ^ 2 + sine ^ 2 = 1) (amplitude : ℂ) :
    Complex.normSq ((⟨cosine, sine⟩ : ℂ) * amplitude) = Complex.normSq amplitude := by
  have length : Complex.normSq (⟨cosine, sine⟩ : ℂ) = 1 := by
    simpa only [Complex.normSq_mk, pow_two] using unit
  rw [Complex.normSq_mul, length, one_mul]

/-- A real initial overlap gives an unchanged X reading and an opposite Y
    reading when the relative phase is reversed. -/
theorem reciprocal_quadratures (overlap cosine sine : ℝ) :
    ((⟨cosine, sine⟩ : ℂ) * (overlap : ℂ)).re = overlap * cosine ∧
    ((⟨cosine, -sine⟩ : ℂ) * (overlap : ℂ)).re = overlap * cosine ∧
    ((⟨cosine, sine⟩ : ℂ) * (overlap : ℂ)).im = overlap * sine ∧
    ((⟨cosine, -sine⟩ : ℂ) * (overlap : ℂ)).im = -(overlap * sine) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [Complex.mul_re, Complex.mul_im] <;> ring

/-- Energy counted in the unit gap of the supplied X-basis spectral reader.
    A subnormalized record contributes its admitted weight to the sum. -/
noncomputable def guideEnergy (admitted : ℝ) (overlap : ℂ) : ℝ := (admitted - overlap.re) / 2

/-- The two opposite plates have the same guide increment over zero plate. -/
theorem guide_energy_increment (admitted overlap cosine sine : ℝ) :
    guideEnergy admitted ((⟨cosine, sine⟩ : ℂ) * (overlap : ℂ)) -
        guideEnergy admitted (overlap : ℂ) = overlap * (1 - cosine) / 2 ∧
    guideEnergy admitted ((⟨cosine, -sine⟩ : ℂ) * (overlap : ℂ)) -
        guideEnergy admitted (overlap : ℂ) = overlap * (1 - cosine) / 2 := by
  obtain ⟨positive, negative, _, _⟩ := reciprocal_quadratures overlap cosine sine
  constructor <;> simp only [guideEnergy, positive, negative, Complex.ofReal_re] <;> ring

end OPH.MamenasVisser.LinkRecoil
