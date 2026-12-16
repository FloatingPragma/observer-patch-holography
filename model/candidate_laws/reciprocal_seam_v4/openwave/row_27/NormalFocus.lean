import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four coplanar stations with axial coordinates −2, −1, 1, 2 in order
1, 2, 5, 6. The normal Jacobi response and inverse spreading intensity
are physical inputs. Normalize each rate by multiplying by length squared.
No distribution of power over emission angles is inferred here. -/

noncomputable section
namespace ReciprocalSeam.NormalFocus

/-- Fractional normal spreading slope for impact squared 3/4 and
radius squared 5. Inputs are squared chord length and squared midpoint
coordinate along the line, measured from closest approach. -/
def f (lengthSq midpointSq : ℝ) : ℝ :=
  (3/4) * lengthSq / (6 * 5^2) *
    (1 - 9 * (3/4 + midpointSq + lengthSq / 20) / (7 * 5))

theorem coefficients :
    f 1 (9/4) = 151/140000 ∧ f 9 (1/4) = 3951/140000 ∧
    2 * (f 9 (1/4) - f 1 (9/4)) = 19/350 := by
  norm_num [f]

/-- Near divided by far, with senders 2, 5 and receivers 1, 6.
The factors may vary between preparations but are shared across partners. -/
def ratio (i21 i56 i26 i51 : ℝ) : ℝ := i21 * i56 / (i26 * i51)

theorem cancel {s₂ s₅ r₁ r₆ short long : ℝ}
    (hs₂ : 0 < s₂) (hs₅ : 0 < s₅) (hr₁ : 0 < r₁) (hr₆ : 0 < r₆)
    (hs : 0 < short) (hl : 0 < long) :
    ratio (s₂*r₁/short) (s₅*r₆/short) (s₂*r₆/long) (s₅*r₁/long) =
      (long / short)^2 := by
  unfold ratio
  field_simp

/-- The two normalized Jacobi factors equal one at the blank. -/
theorem sensitivity {short long : ℝ → ℝ}
    (s₀ : short 0 = 1) (l₀ : long 0 = 1)
    (hs : HasDerivAt short (f 1 (9/4)) 0)
    (hl : HasDerivAt long (f 9 (1/4)) 0) :
    HasDerivAt (fun t => Real.log ((long t / short t)^2)) (19/350) 0 := by
  have h := hl.div hs (by simp [s₀])
  have d := (h.mul h).log (by simp [s₀, l₀])
  simpa only [Pi.div_apply, Pi.mul_apply, sq, s₀, l₀, mul_one, one_mul, div_one, ← two_mul,
    coefficients.2.2] using d

assert_no_sorry coefficients
assert_no_sorry cancel
assert_no_sorry sensitivity

end ReciprocalSeam.NormalFocus
end
