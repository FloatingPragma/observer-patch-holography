import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite algebra conditional on the angular means and class weights below.
The detector law, the entropy ceiling and any physical interpretation of the
two angular readings are separate inputs. -/

namespace ReciprocalSeam.AngularBalance

open Real

/-- Symmetric, mixed and alternating sector weights. The affine identity
only needs normalization, even for signed combinations. -/
structure Weights where
  s : ℝ
  m : ℝ
  a : ℝ
  total : s + m + a = 1

/-- Average conditional readings at dimensions 1, 2, 3 and 4. -/
noncomputable def mean (p : Weights) (u v w z : ℝ) : ℝ :=
  p.s * ((u + 2*v + 3*w + 4*z) / 10) +
  p.m * ((u + 4*v + 3*w) / 8) + p.a * u

noncomputable def area (p : Weights) : ℝ := mean p (1/2) (2/3) (3/4) (4/5)

noncomputable def volume (p : Weights) : ℝ := mean p (1/16) (3/32) (29/256) (65/512)

/-- For x = log 2 and y = log 3 this averages log d. -/
noncomputable def score (p : Weights) (x y : ℝ) : ℝ := mean p 0 x y (2*x)

noncomputable def alpha (x y : ℝ) : ℝ := 20/93 * (75*y - 113*x)
noncomputable def beta (x y : ℝ) : ℝ := 38656/279*x - 6656/93*y
noncomputable def offset (x y : ℝ) : ℝ := 974/279*x - 334/93*y

theorem identity (p : Weights) (x y : ℝ) :
    score p x y = alpha x y * area p + beta x y * volume p + offset x y := by
  unfold score area volume mean alpha beta offset
  linear_combination (974/279*x - 334/93*y) * p.total

theorem signs : 0 < alpha (log 2) (log 3) ∧ 0 < beta (log 2) (log 3) := by
  have h := log_lt_log (show (0 : ℝ) < 2^11 by norm_num)
    (show (2 : ℝ)^11 < 3^7 by norm_num)
  have k := log_lt_log (show (0 : ℝ) < 3^3 by norm_num)
    (show (3 : ℝ)^3 < 2^5 by norm_num)
  rw [log_pow, log_pow] at h k
  norm_num at h k
  unfold alpha beta
  constructor <;> linarith only [h, k]

/-- At equal angular volume divided by π, the full deficit is the
area-corrected entropy difference to the reference. -/
theorem fixed {p r : Weights} {S S₀ : ℝ}
    (same : volume p = volume r)
    (ceiling : S + score p (log 2) (log 3) ≤ log 27)
    (blank : S₀ + score r (log 2) (log 3) = log 27) :
    S + alpha (log 2) (log 3) * area p ≤ S₀ + alpha (log 2) (log 3) * area r ∧
    (S + alpha (log 2) (log 3) * area p = S₀ + alpha (log 2) (log 3) * area r ↔
      S + score p (log 2) (log 3) = log 27) := by
  rw [identity p, same] at ceiling ⊢
  rw [identity r] at blank
  constructor
  · linarith only [ceiling, blank]
  · constructor <;> intro h <;> linarith only [blank, h]

assert_no_sorry identity
assert_no_sorry signs
assert_no_sorry fixed

end ReciprocalSeam.AngularBalance
