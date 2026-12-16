import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed detunings on separately frozen copies. The return-work identities,
common calibration and odd-sign response are premises. These equalities
do not assert energy transfer to the material detector. -/

namespace ReciprocalSeam.DetuningWork

/-- Half of the electric price difference between the two orders. -/
noncomputable def d (χ j E : ℝ) : ℝ := χ * j * (E + j / 2)

theorem half_difference (χ j E : ℝ) :
    d χ j E = (χ * (E + j)^2 - χ * E^2) / 2 := by
  unfold d
  ring

/-- p is the hop rate and o the odd rate, measured on different copies. -/
theorem signed_ratio (p o g δ : ℝ) (hp : 0 < p) (hg : 0 < g)
    (odd : o = 1 / 2 - p * δ / g) :
    (1 / 2 - o) / p = δ / g := by
  rw [odd, sub_sub_cancel, div_eq_div_iff hp.ne' hg.ne', div_mul_cancel₀ _ hg.ne']
  ring

/-- W is raw work. H includes the incident-field correction from the blank. -/
theorem one (χ j E₀ Er Eoff W H : ℝ)
    (work : W = -χ * j * (Er - E₀))
    (blank : H = W + χ * j * (Eoff - E₀)) :
    d χ j E₀ - d χ j Er = W ∧ d χ j Eoff - d χ j Er = H := by
  rw [blank, work]
  unfold d
  constructor <;> ring

/-- Both contacts are read after the same joint pulse. Their returned fields
can contain cross terms from the shared update. -/
theorem two (χ j k E₀ F₀ Er Fr Eoff Foff W H : ℝ)
    (work : W = -χ * (j * (Er - E₀) + k * (Fr - F₀)))
    (blank : H = W + χ * (j * (Eoff - E₀) + k * (Foff - F₀))) :
    (d χ j E₀ - d χ j Er) + (d χ k F₀ - d χ k Fr) = W ∧
    (d χ j Eoff - d χ j Er) + (d χ k Foff - d χ k Fr) = H := by
  rw [blank, work]
  unfold d
  constructor <;> ring

assert_no_sorry half_difference
assert_no_sorry signed_ratio
assert_no_sorry one
assert_no_sorry two

end ReciprocalSeam.DetuningWork
