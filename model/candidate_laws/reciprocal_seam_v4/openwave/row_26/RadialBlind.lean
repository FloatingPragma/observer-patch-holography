import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite ambiguity for diameter measurements. In the proposed unit-lapse
metric the radial length coordinate is held fixed. The volume and rim
derivatives below come from the spherical survey. This file checks their
scalar combination and the invertibility of the three-radius response. -/

namespace ReciprocalSeam.RadialBlind

abbrev Triple := ℝ × ℝ × ℝ

/-- Fractional rim variation of r(ℓ) at the reference ℓ = jL. -/
def rim (a : Triple) (j : ℝ) : ℝ :=
  a.1*j^2 + a.2.1*j^4 + a.2.2*j^6

/-- Fractional volume variation at that same radial coordinate, from
integrating twice the rim profile against the normalized radial weight. -/
noncomputable def volume (a : Triple) (j : ℝ) : ℝ :=
  6*(a.1*j^2/5 + a.2.1*j^4/7 + a.2.2*j^6/9)

/-- First variation of B = 3V/(4πR³) about B = 1. -/
noncomputable def slope (a : Triple) (j : ℝ) : ℝ :=
  volume a j - 3*rim a j

theorem weights (a : Triple) (j : ℝ) :
    slope a j = -(9/5)*a.1*j^2 - (15/7)*a.2.1*j^4 - (7/3)*a.2.2*j^6 := by
  unfold slope volume rim
  ring

noncomputable def survey (a : Triple) : Triple :=
  (slope a 1, slope a 2, slope a 3)

/-- First interpolate at squared radii 1, 4, 9 with zero constant term,
then undo the three weights. -/
noncomputable def coefficients (b : Triple) : Triple :=
  (-(5/9)*(3*b.1/2 - 3*b.2.1/20 + b.2.2/90),
   -(7/15)*(-13*b.1/24 + b.2.1/6 - b.2.2/72),
   -(3/7)*(b.1/24 - b.2.1/60 + b.2.2/360))

theorem realizes (b : Triple) : survey (coefficients b) = b := by
  rcases b with ⟨x,y,z⟩
  unfold survey
  simp only [weights, coefficients, Prod.mk.injEq]
  exact ⟨by ring, by ring, by ring⟩

theorem recovers (a : Triple) : coefficients (survey a) = a := by
  rcases a with ⟨x,y,z⟩
  simp only [coefficients, survey, weights, Prod.mk.injEq]
  exact ⟨by ring, by ring, by ring⟩

/-- Uniqueness is restricted to these three polynomial coefficients. -/
theorem unique (b : Triple) : ∃! a : Triple, survey a = b := by
  refine ⟨coefficients b, realizes b, ?_⟩
  intro a ha
  rw [← ha, recovers]

assert_no_sorry weights
assert_no_sorry realizes
assert_no_sorry recovers
assert_no_sorry unique

end ReciprocalSeam.RadialBlind
