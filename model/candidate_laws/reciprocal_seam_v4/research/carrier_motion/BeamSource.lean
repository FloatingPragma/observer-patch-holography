import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamSource

/-- Excess of the two correct-sign hit rates over one. -/
def pair (F : ℝ → ℝ) (d : ℝ) : ℝ := (1-F (-d))+F d-1

/-- No symmetry or Gaussian assumption on the incident background. -/
theorem ordering {F : ℝ → ℝ} (h : StrictMono F) : StrictMono (pair F) := by
  intro x y lt
  unfold pair
  linarith [h lt, h (neg_lt_neg lt)]

/-- A local electrical displacement bypasses the transfer.
    Its comparator can have the same unknown threshold. -/
theorem calibration {F : ℝ → ℝ} (h : StrictMono F) (g a t : ℝ) (ha : a ≠ 0) :
    pair F (a*g-t) = pair F (a-t) ↔ g=1 := by
  constructor
  · intro eq
    have e := (ordering h).injective eq
    apply mul_left_cancel₀ ha
    linarith
  · intro eq
    simp [eq]

theorem opposite (F : ℝ → ℝ) : pair F 0=0 := by simp [pair]

/-- Any pure gain increase moves both correct-sign rates together.
    An opposed pair requires a further change in the experiment. -/
theorem sameDirection {F : ℝ → ℝ} (h : StrictMono F) {d e : ℝ} (lt : d < e) :
    1-F (-d) < 1-F (-e) ∧ F d < F e := by
  exact ⟨sub_lt_sub_left (h (neg_lt_neg lt)) 1, h lt⟩

/-- With a fixed threshold the weighted two-arm timing difference
    reverses sign under reversing the pilot. -/
theorem shift (p q : ℝ) :
    (3-p)-(3-q) = -((3-(1-p))-(3-(1-q))) := by ring

/-- Capping misses at three and subtracting the relay's lost opportunity
    leaves the nominal propagation time up to the detection mismatch. -/
theorem latency (home relay : ℝ) :
    (3-home)-(1-relay)-2=relay-home := by ring

theorem mixture (v h g i a b c d : ℝ) :
    (v*a+h*b+g*c+i*d)-(a+b+c+d)/2 =
      (v-1/2)*a+(h-1/2)*b+(g-1/2)*c+(i-1/2)*d := by ring

assert_no_sorry ordering
assert_no_sorry calibration
assert_no_sorry sameDirection
assert_no_sorry opposite
assert_no_sorry shift
assert_no_sorry latency
assert_no_sorry mixture

end ReciprocalSeamV4.BeamSource
