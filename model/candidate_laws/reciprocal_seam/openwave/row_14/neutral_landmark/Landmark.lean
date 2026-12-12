import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite inferences for the occupied neutral landmark, trivalent ranges and
a separately returned charge. Inputs include the measured conditioned
moments and the incidence calibration on one complete component.
-/

namespace ReciprocalSeam.NeutralLandmark

/-- A trivalent nine-site support has at most thirteen internal edges.
Each connected triple needs at least two within edges. Counts are in
unordered pairs. Multiply elementary charge by 81 to clear denominators. -/
theorem inner (within across core shell : Int)
    (degree : 2*(within+across) ≤ 27) (linked : 6 ≤ within)
    (observed : core = 6*within - 2*across)
    (neutral : core + shell = 0) :
    22 ≤ core ∧ shell ≤ -22 := by
  omega

/-- Any sign-blind placement which gives the measured conditional
raw charges has the same two oriented pair responses. -/
theorem conditional_pairs {a b : ℝ}
    (member : 9*a = 1/3) (other : 9*b = -1/9) :
    81*(a+a) = 6 ∧ 81*(b+b) = -2 := by
  constructor <;> linarith

/-- A difference of two program references at two phase settings.
Each count bank reports a cosine or sine weighted signed average. -/
theorem four_scores {a b c d A B C D e : ℝ}
    (ha : -e ≤ A-a ∧ A-a ≤ e) (hb : -e ≤ B-b ∧ B-b ≤ e)
    (hc : -e ≤ C-c ∧ C-c ≤ e) (hd : -e ≤ D-d ∧ D-d ≤ e) :
    -324*e ≤ 81*((A+B-C-D) - (a+b-c-d)) ∧
    81*((A+B-C-D) - (a+b-c-d)) ≤ 324*e := by
  obtain ⟨ha1,ha2⟩ := ha
  obtain ⟨hb1,hb2⟩ := hb
  obtain ⟨hc1,hc2⟩ := hc
  obtain ⟨hd1,hd2⟩ := hd
  constructor <;> linarith

/-- A gradient correction j to a link of electric displacement e. The
last term vanishes on summing when j has zero pairing with every curl. -/
theorem adjustment (e j curl : ℝ) :
    ((e+j)^2 - (e+j)*curl/3)/18 - (e^2 - e*curl/3)/18 =
      j^2/18 + e*j/9 - j*curl/54 := by ring

/-- A linear detector calibrated on all neutral columns and zero on
a constant column has a unique extension. This hypothesis on constants
is an independent choice of reference. -/
theorem uniform_extension {V : Type*} [AddCommGroup V]
    (f g : V → ℝ) (x balanced common : V)
    (hf : ∀ a b, f (a+b) = f a + f b)
    (hg : ∀ a b, g (a+b) = g a + g b)
    (split : x = balanced + common) (agree : f balanced = g balanced)
    (zero_f : f common = 0) (zero_g : g common = 0) : f x = g x := by
  rw [split, hf, hg, agree, zero_f, zero_g]

end ReciprocalSeam.NeutralLandmark
