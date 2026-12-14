import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A finite inverse from three arrival differences. All hypotheses are in
survey units. Optical distance and the physical Einstein premises are separate. -/

namespace ReciprocalSeam.SixRadii

/-- Invert the measured contrast changes. The fifth-path result is held out. -/
theorem receiver {o m i a b c d : ℝ}
    (ha : 8*a = 3*o) (hb : 32*b = 9*o + 9*m)
    (hc : 128*c = 9*o + 18*m + 21*i)
    (hd : 512*d = -33*o + 24*m + 9*i) :
    o = 8*a/3 ∧ m = 32*b/9 - 8*a/3 ∧
    i = 8*a/7 - 64*b/21 + 128*c/21 ∧
    336*d = -93*a + 38*b + 36*c := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- Equal readings on all three rest moments force equal contact means.
The equations concern differences of two readings on the same guide. -/
theorem regions {o m i : ℝ}
    (first : 9*o + 9*m + 9*i = 0)
    (middle : 87*o + 66*m + 45*i = 0)
    (outer : 333*o + 186*m + 105*i = 0) :
    o = 0 ∧ m = 0 ∧ i = 0 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- A sufficient measurement at 288, in terms of contrast rather than hit rate. -/
theorem middle_only {o m i d₁ d₂ d₃ : ℝ}
    (short : 3*o = 0) (next : 9*o + 9*m = 0)
    (far : 9*o + 18*m + 21*i = 7/2)
    (a : d₁ = 9*o + 9*m + 9*i)
    (b : d₂ = 87*o + 66*m + 45*i)
    (c : d₃ = 333*o + 186*m + 105*i) :
    o = 0 ∧ m = 0 ∧ i = 1/6 ∧ 2*(d₂-d₁)/3 = 4 ∧ 2*(d₃-d₂)/5 = 4 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- If the three linearized beam identities hold, all three changes vanish. -/
theorem optics {o m i : ℝ}
    (abc : -19*o + 20*m + 7*i = 0)
    (abd : -21*o - 4*m + i = 0)
    (abe : -39*o - 42*m - 43*i = 0) :
    o = 0 ∧ m = 0 ∧ i = 0 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- An exchangeable component can add x to the fourth-link reading.
The extra signal from the far end separates that term from the central sign. -/
theorem decompose {o m i a b c d x : ℝ}
    (ha : 8*a = 3*o) (hb : 32*b = 9*o + 9*m)
    (hc : 128*(c-x) = 9*o + 18*m + 21*i)
    (hd : 512*(d-5*x/2) = -33*o + 24*m + 9*i) :
    x = (d - (-93*a + 38*b + 36*c)/336)*28/67 ∧
    603*i = 264*a - 1664*b + 3840*c - 1536*d := by
  constructor <;> linarith

assert_no_sorry decompose
assert_no_sorry receiver
assert_no_sorry regions
assert_no_sorry middle_only
assert_no_sorry optics

end ReciprocalSeam.SixRadii
