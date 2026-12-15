import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Algebra of supplied nested angular moments at the uniform flagged blank.
The measured odd response, logical entropy slope and any link to proper
volume or area are separate inputs. -/

namespace ReciprocalSeam.AngularCollar

open Real

/-- b and t change the coefficients of log 2 and log 3 on the triple,
o changes the pair odd rate, and f changes the public triple probability. -/
noncomputable def volume (b t o f : ℝ) : ℝ :=
  3 / 4 * (25 / 768 * b + 113 / 2304 * t) - 23 / 6144 * o + 25 / 3456 * f

noncomputable def area (b t o f : ℝ) : ℝ :=
  3 / 4 * (13 / 90 * b + 151 / 540 * t) - 5 / 288 * o + 13 / 405 * f

noncomputable def score (x y b t o f : ℝ) : ℝ :=
  3 / 4 * (x*b + y*t) + (x/12 - y/8)*o + 2*x/9 * f

theorem restore {b t o f : ℝ} (x y : ℝ) (h : volume b t o f = 0) :
    area b t o f = 93/2000*t - 3/4000*o ∧
    score x y b t o f = (75*y-113*x)/100*t + (119*x-75*y)/600*o := by
  unfold volume at h
  unfold area score
  constructor
  · linear_combination 1664/375 * h
  · linear_combination 768*x/25 * h

theorem unchanged_pair {b t f : ℝ} (x y : ℝ) (h : volume b t 0 f = 0) :
    score x y b t 0 f = 20/93 * (75*y-113*x) * area b t 0 f := by
  rw [(restore x y h).1, (restore x y h).2]
  ring

theorem control {b o f : ℝ} (h : volume b 0 o f = 0) (ho : o < 0) :
    0 < area b 0 o f ∧ score (log 2) (log 3) b 0 o f < 0 := by
  have lt := log_lt_log (show (0 : ℝ) < 3^75 by norm_num)
    (show (3 : ℝ)^75 < 2^119 by norm_num)
  rw [log_pow, log_pow] at lt
  norm_num at lt
  rw [(restore (log 2) (log 3) h).1, (restore (log 2) (log 3) h).2]
  constructor
  · linarith only [ho]
  · rw [mul_zero, zero_add]
    exact mul_neg_of_pos_of_neg (by linarith only [lt]) ho

assert_no_sorry restore
assert_no_sorry unchanged_pair
assert_no_sorry control

end ReciprocalSeam.AngularCollar
