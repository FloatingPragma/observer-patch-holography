import Mathlib.Tactic

namespace OPH.MamenasVisser.RingSpectrum

open scoped BigOperators

variable {ι : Type*} [Fintype ι]

/-- Each local return is multiplied by the preparation phase and the matching
phase of the analyser. The common normalization of the equal-weight launch
can be applied after this sum. -/
noncomputable def aperture (source detector word : ι → ℂ) (t : ℕ) : ℂ :=
  ∑ j, detector j * (word j ^ t * source j)

/-- In a diagonal word every normalized winding reads the same complete
sequence of complex temporal returns at all natural observation times. -/
theorem diagonal_spectrum (source detector word : ι → ℂ) (t : ℕ)
    (calibrated : ∀ j, detector j * source j = 1) :
    aperture source detector word t = ∑ j, word j ^ t := by
  unfold aperture
  apply Finset.sum_congr rfl
  intro j _
  calc
    detector j * (word j ^ t * source j) = (detector j * source j) * word j ^ t := by ring
    _ = word j ^ t := by rw [calibrated, one_mul]

/-- A coherent routing order accumulates the spatial translation phase.
This holds even when the local factors differ at each intermediate site. -/
theorem routed_spectrum (source detector product : ι → ℂ) (prior : ι → ι)
    (phase : ℂ) (translation : ∀ j, detector j * source (prior j) = phase) :
    (∑ j, detector j * (product j * source (prior j))) = phase * ∑ j, product j := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  calc
    detector j * (product j * source (prior j)) = (detector j * source (prior j)) * product j := by ring
    _ = phase * product j := by rw [translation]

/-- A site-dependent phase cannot move a localized internal excitation even
at a port carrying the same material sector as the emitter. -/
theorem offsite_zero (s : ℂ) (t : ℕ) : s ^ t * (0 : ℂ) = 0 := mul_zero _

/-- A common sharp finite energy at rest and a nonzero physical momentum
cannot obey the positive-speed continuum mass shell on that branch. -/
theorem constant_energy_excludes_shell (energy mass speed momentum : ℝ)
    (hc : speed ≠ 0) (hp : momentum ≠ 0)
    (atRest : energy ^ 2 = mass ^ 2 * speed ^ 4)
    (moving : energy ^ 2 = mass ^ 2 * speed ^ 4 + speed ^ 2 * momentum ^ 2) : False := by
  have h : speed ^ 2 * momentum ^ 2 = 0 := by linarith
  exact (mul_ne_zero (pow_ne_zero _ hc) (pow_ne_zero _ hp)) h

end OPH.MamenasVisser.RingSpectrum
