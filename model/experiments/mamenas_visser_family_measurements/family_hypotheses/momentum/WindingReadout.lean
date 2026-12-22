import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.WindingReadout

/-- On an even periodic chart, adding half the zone adds pi to the phase
    of a one-site conditional translation. The second coefficient includes
    the imaginary unit and the signed routing matrix. -/
noncomputable def shift {A : Type*} [AddCommGroup A] [Module ℝ A] (one turn : A) (q : ℝ) : A :=
  Real.cos q • one - Real.sin q • turn

theorem half_zone_shift {A : Type*} [AddCommGroup A] [Module ℝ A] (one turn : A) (q : ℝ) :
    shift one turn (q + Real.pi) = -shift one turn q := by
  simp only [shift, Real.cos_add_pi, Real.sin_add_pi, neg_smul]
  abel

def signed {A : Type*} [Neg A] (odd : Bool) (x : A) : A :=
  if odd then -x else x

/-- The sign from shifting any set of axes commutes through the word. -/
theorem word_product {A : Type*} [Ring A] (p q : Bool) (x y : A) :
    signed p x * signed q y = signed (p.xor q) (x*y) := by
  cases p <;> cases q <;> simp [signed]

/-- Two accepted ticks have identical complete transfer matrices at the
    translated winding, including when the tick order alternates. -/
theorem two_ticks {A : Type*} [Ring A] (p : Bool) (first second : A) :
    signed p second * signed p first = second * first := by
  cases p <;> simp [signed]

end OPH.MamenasVisser.WindingReadout

